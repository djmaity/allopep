"""Command line, stage orchestration, and validation invocation."""

import argparse
import csv
import filecmp
import os
import shutil
from pathlib import Path

from . import gaps
from .dynamics import check_md_dependencies, run_dynamics_stage
from .dynamics.models import PLATFORM_CHOICES, PRECISION_CHOICES, MDConfig
from .layout import OUTPUT_BASE, REPO_ROOT, OutputLayout
from .outputs import DesignOutput, load_round_outputs, site_rounds
from .peptide_exports import export_peptides
from .process_control import run_logged
from .pymol_session import (write_allosteric_site_visualization,
                            write_pymol_session)
from .ranking import check_vina_dependencies, rank_pepglad_outputs
from .sampling import (SamplingConfig, SamplingController, require_resume,
                       sampling_lock, select_valid_designs)
from .validation_reports import read_rows, run_ost, write_manifest


def _max_rank(value):
    if value == 'all':
        return value
    try:
        rank = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError('expected a positive integer or "all"') from exc
    if rank < 1:
        raise argparse.ArgumentTypeError('expected a positive integer or "all"')
    return rank


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        prog='allopep',
        description='Pipeline for allosteric peptide design',
    )
    parser.add_argument('pdb_file')
    parser.add_argument('-o', '--output-dir', default=OUTPUT_BASE, type=Path,
                        help='Parent folder for results, which are written '
                        'to OUTPUT_DIR/<input-stem>_output/ '
                        '(default: ./output)')
    parser.add_argument('-r', '--max_rank', default='all', type=_max_rank,
                        help='Number of ranked GAPS pockets to design (default: "all"; or a positive integer)')
    parser.add_argument('-l', '--length_min', default=5, type=int,
                        help='Minimum length of the predicted peptide')
    parser.add_argument('-L', '--length_max', default=10, type=int,
                        help='Maximum length of the predicted peptide')
    parser.add_argument('-n', '--num_samples', default=10, type=int,
                        help='Number of physically valid complexes '
                        '(default: 10 across all sites)')
    parser.add_argument('--peptides-per-site', action='store_true',
                        help='Request -n valid complexes per site instead '
                        'of across all sites')
    parser.add_argument('--attempt-multiplier', default=1000, type=int,
                        help='Attempt budget is this positive integer times '
                        '-n; per site with --peptides-per-site '
                        '(default: 1000)')
    parser.add_argument('--max_num_peptides', default=None, type=int,
                        help='Absolute attempt cap, per site with '
                        '--peptides-per-site; overrides '
                        '--attempt-multiplier times -n')
    parser.add_argument('--round-timeout-seconds', default=3600, type=int,
                        help='Deadline for generation, relaxation and validation of one round (default: 3600)')
    parser.add_argument('-c', '--peptide-chain', default=None,
                        help='Known peptide chain ID; uses PepGLAD summary if omitted')
    existing = parser.add_mutually_exclusive_group()
    existing.add_argument('-v', '--validate-existing', action='store_true',
                          help='Check existing PepGLAD PDBs without rerunning design or scoring')
    existing.add_argument('-R', '--rank-existing', action='store_true',
                          help='Validate and rank existing PepGLAD PDBs with Vina')
    existing.add_argument('--resume', action='store_true',
                          help='Resume sampling using saved rounds and cumulative attempt budgets')
    existing.add_argument('--md-existing', action='store_true',
                          help='Simulate the complexes a previous run already '
                          'selected and ranked, without redesigning or '
                          'rescoring them')
    _add_md_arguments(parser)
    return parser.parse_args(argv)


def _add_md_arguments(parser):
    """Molecular dynamics and cross-correlation settings.

    The stage is opt-in because one hundred nanoseconds per candidate is
    days of GPU time for a cohort of ten.
    """
    group = parser.add_argument_group(
        'molecular dynamics and cross-correlation')
    group.add_argument('--md', action='store_true',
                       help='After ranking, simulate the selected complexes '
                       'and write their dynamic cross-correlation matrices')
    group.add_argument('--md-top-n', default=10, type=_max_rank,
                       help='Candidates to simulate, best Vina rank first '
                       '(default: 10; or "all")')
    group.add_argument('--md-ns', default=100.0, type=float,
                       help='Production length per candidate in nanoseconds '
                       '(default: 100)')
    group.add_argument('--md-equilibration-ns', default=10.0, type=float,
                       help='Equilibration per candidate in nanoseconds, '
                       'excluded from the matrices (default: 10)')
    group.add_argument('--md-frame-ps', default=20.0, type=float,
                       help='Trajectory frame interval in picoseconds '
                       '(default: 20)')
    group.add_argument('--md-timestep-fs', default=4.0, type=float,
                       help='Integration timestep in femtoseconds; the '
                       'default relies on hydrogen mass repartitioning '
                       '(default: 4)')
    group.add_argument('--md-platform', default='auto',
                       choices=PLATFORM_CHOICES,
                       help='OpenMM platform (default: auto, the fastest '
                       'usable one)')
    group.add_argument('--md-precision', default='mixed',
                       choices=PRECISION_CHOICES,
                       help='GPU precision (default: mixed)')
    group.add_argument('--md-seed', default=0, type=int,
                       help='Integrator and velocity seed (default: 0)')
    group.add_argument('--md-deadline-hours', default=0.0, type=float,
                       help='Stop simulating at a checkpoint after this many '
                       'hours; runs stay resumable (default: no limit)')
    group.add_argument('--dccm-discard-ns', default=0.0, type=float,
                       help='Extra production time excluded from the '
                       'matrices (default: 0)')


def _reuse_option(args):
    """Name the option that asked for saved results, for messages."""
    if args.validate_existing:
        return '--validate-existing'
    if args.rank_existing:
        return '--rank-existing'
    if args.md_existing:
        return '--md-existing'
    return '--resume'


def md_config(args):
    """Resolve the simulation protocol, validating it before any GPU time."""
    return MDConfig(
        production_ns=args.md_ns,
        equilibration_ns=args.md_equilibration_ns,
        frame_interval_ps=args.md_frame_ps,
        timestep_fs=args.md_timestep_fs,
        platform=args.md_platform, precision=args.md_precision,
        seed=args.md_seed, deadline_hours=args.md_deadline_hours,
        top_n=args.md_top_n, dccm_discard_ns=args.dccm_discard_ns)


def load_selected_designs(layout):
    """Recover the candidates a previous run selected, for ``--md-existing``.

    The peptide table is the published record of what was selected, so the
    simulation cohort matches the earlier run without redesigning or
    revalidating anything.
    """
    table = layout.peptides_csv
    if not table.is_file():
        raise FileNotFoundError(
            f'--md-existing needs {table}; run the pipeline far enough to '
            'publish the peptide table first')
    designs = []
    with table.open(newline='', encoding='utf-8') as handle:
        for row in csv.DictReader(handle):
            if row.get('validation_status') != 'valid':
                continue
            site, sample = int(row['site']), int(row['sample'])
            designs.append(DesignOutput(
                path=layout.valid_complex_file(site, sample),
                site=site, sample=sample,
                sequence=row.get('peptide_sequence', ''),
                peptide_chain=row['peptide_chain'],
                receptor_chains=tuple(
                    filter(None, (row.get('receptor_chains') or '').split(';')))))
    if not designs:
        raise FileNotFoundError(
            f'{table} lists no valid complexes to simulate')
    designs.sort(key=lambda design: (design.site, design.sample))
    return designs


def load_ranked_rows(layout):
    """Read the Vina ranking if it is there; MD order is a preference."""
    if not layout.vina_ranked.is_file():
        return []
    with layout.vina_ranked.open(newline='', encoding='utf-8') as handle:
        return list(csv.DictReader(handle))


def run_dynamics(valid_designs, layout, config):
    """Simulate the selected cohort and report where the results landed."""
    summaries, dccm_rows, complete = run_dynamics_stage(
        valid_designs, layout, config,
        ranked_rows=load_ranked_rows(layout))
    if not summaries:
        print('No candidates were available to simulate')
        return True
    print(f'Simulated {len(summaries)} candidates; see {layout.md_summary}')
    analysed = sum(1 for row in dccm_rows if row['status'] == 'ok')
    print(f'Wrote {analysed} cross-correlation matrices; '
          f'see {layout.dccm_summary}')
    dissociated = [row['id'] for row in summaries
                   if row.get('peptide_dissociated') is True]
    if dissociated:
        print('The peptide lost receptor contact in: '
              + ', '.join(dissociated)
              + '. Their matrices do not describe a complex.')
    if not complete:
        print('Some simulations stopped short of the requested production '
              'length; rerun with --md-existing to continue them.')
    return complete


def require_existing_output(layout, option):
    """Refuse the saved-result modes when that output is not present.

    The output directory comes from ``-o`` and the working directory,
    so a mismatch with the original run would otherwise silently start
    a fresh run under ``--resume``.
    """
    designs = layout.designs_dir
    if (layout.sampling_summary.is_file()
            or (designs.is_dir() and any(designs.iterdir()))):
        return
    raise FileNotFoundError(
        f'{option} found no previous AlloPep results in '
        f'{layout.root.resolve()}; pass the same -o/--output-dir and run '
        'from the same directory as the original run')


def prepare_input_pdb(input_pdb, layout, validate_existing=False):
    """Keep the input PDB with its output and reuse it for later validation."""
    input_pdb = Path(input_pdb)
    out_dir = layout.root
    saved_pdb = out_dir / input_pdb.name
    if validate_existing and saved_pdb.is_file():
        return str(saved_pdb.resolve())

    source = input_pdb.resolve()
    if not source.is_file():
        raise FileNotFoundError(source)
    if not validate_existing:
        out_dir.mkdir(parents=True, exist_ok=True)
        if source != saved_pdb.resolve():
            if saved_pdb.is_file():
                if not filecmp.cmp(source, saved_pdb, shallow=False):
                    raise ValueError(
                        f'{out_dir} already contains a different input PDB: '
                        f'{saved_pdb}'
                    )
            else:
                shutil.copy2(source, saved_pdb)
        return str(saved_pdb.resolve())
    return str(source)


def run_pepglad_round(config, pdb_file, pocket_file, round_dir, count, *, deadline):
    """Generate one isolated round; the controller owns IDs and attempt budgets."""
    env = os.environ.copy()
    env['RAY_ACCEL_ENV_VAR_OVERRIDE_ON_ZERO'] = '0'
    pdbfixer_warning = (
        'ignore:pkg_resources is deprecated as an API:'
        'UserWarning:pdbfixer.pdbfixer'
    )
    env['PYTHONWARNINGS'] = ','.join(filter(None, (
        env.get('PYTHONWARNINGS'), pdbfixer_warning,
    )))
    run_logged([
        'conda', 'run', '--no-capture-output', '-n', 'PepGLAD',
        'python', '-m', 'api.run', '--mode', 'codesign',
        '--pdb', str(Path(pdb_file).resolve()),
        '--pocket', str(Path(pocket_file).resolve()),
        '--out_dir', str(Path(round_dir).resolve()),
        '--length_min', str(config.length_min),
        '--length_max', str(config.length_max),
        '--n_samples', str(count),
    ], cwd=REPO_ROOT / 'PepGLAD', env=env,
        log_file=round_dir / 'pepglad.log', deadline=deadline)


def run_pepglad(config, pdb_file, layout, contexts):
    with sampling_lock(layout):
        controller = SamplingController(
            config, pdb_file, layout, contexts,
            run_pepglad_round, run_openstructure_validation)
        session = write_allosteric_site_visualization(layout)
        print(f'Allosteric site visualization: {session.with_suffix(".pml")} and {session}')
        return controller.run()


def run_openstructure_validation(generated, directory, layout, peptide_chain, input_pdb,
                                *, deadline=None, allow_errors=False):
    """Check generated complexes and return the designs that pass."""
    csv_file, jsonl_file, manifest = layout.validation_reports(directory)
    write_manifest(generated, manifest, input_pdb)
    run_ost(manifest, csv_file, jsonl_file, peptide_chain, deadline=deadline,
            log_file=directory / 'validation.log')
    _, rows, by_path = read_rows(csv_file, generated)
    errors = [row for row in rows if row['status'] == 'error']
    if errors and not allow_errors:
        raise RuntimeError(f'{len(errors)} OpenStructure checks failed; see {csv_file}')
    valid = []
    for row in rows:
        design = by_path[row['path']]
        if row['status'] == 'error':
            continue
        if row['peptide_chain'] != design.peptide_chain:
            raise RuntimeError(f'OpenStructure peptide chain differs for {row["path"]}')
        if row['status'] == 'valid':
            valid.append(design)
    return valid


def find_existing_pepglad_outputs(layout):
    designs = []
    for site_dir in layout.designs_dir.glob('*_codesign'):
        site = layout.site_number(site_dir)
        if site is None:
            continue
        for entry in site_rounds(site_dir, layout.prefix):
            outputs, _ = load_round_outputs(
                entry['directory'], site, layout.prefix,
                entry['start'], entry['count'], partial=True)
            designs.extend(outputs)
    designs.sort(key=lambda design: (design.site, design.sample))
    return designs


def sampling_config(args):
    """Resolve the attempt budget and validate the settings."""
    if args.attempt_multiplier < 1:
        raise ValueError('--attempt-multiplier must be positive')
    return SamplingConfig(
        length_min=args.length_min, length_max=args.length_max,
        num_samples=args.num_samples,
        max_attempts=(args.max_num_peptides if args.max_num_peptides is not None
                      else args.attempt_multiplier * args.num_samples),
        round_timeout_seconds=args.round_timeout_seconds,
        peptide_chain=args.peptide_chain, resume=args.resume,
        peptides_per_site=args.peptides_per_site,
    )


def main(argv=None):
    args = parse_args(argv)
    config = sampling_config(args)
    dynamics = md_config(args) if (args.md or args.md_existing) else None
    if not (args.validate_existing or args.md_existing):
        check_vina_dependencies()
    if dynamics is not None:
        check_md_dependencies(dynamics)
    layout = OutputLayout.for_input(args.pdb_file, args.output_dir)
    if args.md_existing:
        designs = load_selected_designs(layout)
        complete = run_dynamics(designs, layout, dynamics)
        return 0 if complete else 2
    reuse_existing = args.validate_existing or args.rank_existing
    if reuse_existing or config.resume:
        require_existing_output(layout, _reuse_option(args))
    if not reuse_existing:
        require_resume(layout, config.resume)
    pdb_file = prepare_input_pdb(args.pdb_file, layout, reuse_existing)
    layout.score_dir.mkdir(parents=True, exist_ok=True)
    validation_csv = layout.validation_reports(layout.score_dir)[0]
    shortfall = False
    if reuse_existing:
        generated = find_existing_pepglad_outputs(layout)
        if not generated:
            raise FileNotFoundError(f'No PepGLAD PDBs found under {layout.root}')
        session = write_allosteric_site_visualization(layout)
        print(f'Allosteric site visualization: {session.with_suffix(".pml")} and {session}')
        valid_designs = run_openstructure_validation(
            generated, layout.score_dir, layout, config.peptide_chain, pdb_file)
        valid_designs = select_valid_designs(valid_designs, config)
        sites = {design.site for design in generated}
        sites.update(site for pocket in layout.sites_dir.glob('*.json')
                     if (site := layout.site_number(pocket)) is not None)
        target = config.num_samples * (len(sites)
                                       if config.peptides_per_site else 1)
        shortfall = len(valid_designs) < target
    else:
        gaps.run_gaps(pdb_file, out_dir=str(layout.root))
        contexts = gaps.select_guidance_contexts(
            pdb_file, layout.gaps_scores, max_rank=args.max_rank,
        )
        print(f'Designing against {len(contexts)} GAPS-guided sites')
        result = run_pepglad(config, pdb_file, layout, contexts)
        valid_designs = result.selected
        shortfall = result.shortfall
        print(f'Sampling summary: {result.summary_path}')

    if not valid_designs and not args.validate_existing:
        for report in (layout.vina_ranked, layout.vina_results,
                       layout.vina_manifest):
            report.unlink(missing_ok=True)

    scored, scoring_error, ranked = False, '', []
    try:
        pymol_session = write_pymol_session(valid_designs, layout)
        print(f'PyMOL session: {pymol_session}')
        if valid_designs and not args.validate_existing:
            scored = True
            ranked = rank_pepglad_outputs(valid_designs, layout)
        if valid_designs and dynamics is not None:
            # After ranking, so the Vina order decides which candidates earn
            # the GPU time, and inside this block so the peptide table is
            # still exported if the simulations fail.
            if not run_dynamics(valid_designs, layout, dynamics):
                shortfall = True
    except Exception as exc:
        scoring_error = str(exc)
        raise
    finally:
        table = export_peptides(valid_designs, layout, pdb_file,
                                scored=scored, scoring_error=scoring_error)
        print(f'Selected valid complexes: {layout.valid_complexes_dir}')
        print(f'Peptide table: {table}')

    if not valid_designs:
        print('No PepGLAD structures passed OpenStructure validation; '
              f'see {validation_csv}')
    elif not args.validate_existing:
        failures = len(valid_designs) - len(ranked)
        print(f'Ranked {len(ranked)} PepGLAD structures by Vina score_total '
              f'({failures} scoring failures); '
              f'see {layout.vina_ranked} and {layout.vina_results}')
    if shortfall:
        print('The requested valid-complex count was not reached; '
              'partial results were retained. Exiting with status 2.')
    return 2 if shortfall else 0
