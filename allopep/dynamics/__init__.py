"""Molecular dynamics and dynamic cross-correlation of ranked candidates.

This stage is opt-in and expensive: one hundred nanoseconds per candidate is
days of GPU time for a cohort of ten. So it checks its dependencies before
anything starts, keeps every run resumable, and refuses to continue a
trajectory under a protocol that did not produce it.

It reports matrices, plots and run diagnostics. It does not rank: nothing
here is calibrated to say that a larger correlation change means a better
peptide, and the Vina ranking remains the pipeline's only ordering.
"""

import shutil

from ..fileio import (atomic_csv, atomic_json, atomic_path,
                      exclusive_lock, sha256)
from . import dccm as dccm_module
from . import plots, records, simulate
from .models import (DCCM_KINDS, FORCE_FIELD_FILES, PROTOCOL_ID, MDConfig,
                     MDJob)
from .platforms import select_platform

__all__ = [
    'MDConfig', 'MDJob', 'PROTOCOL_ID', 'check_md_dependencies',
    'run_dynamics_stage', 'select_jobs',
]

#: Rough disk cost per candidate, in bytes, for the solute-only trajectory.
_BYTES_PER_FRAME_ATOM = 12


def check_md_dependencies(config=None):
    """Fail before any GPU time on a problem we can see now.

    Mirrors ``ranking.check_vina_dependencies``: a missing package or an
    unusable platform must be reported in seconds, not after a day of
    simulation.
    """
    import importlib

    missing = []
    for module in ('openmm', 'prody', 'matplotlib', 'numpy'):
        try:
            importlib.import_module(module)
        except ImportError as exc:
            missing.append(f'{module} ({exc})')
    if missing:
        raise RuntimeError(
            'Molecular dynamics needs these packages in the allopep '
            'environment: ' + ', '.join(missing))

    config = config or MDConfig()
    try:
        simulate.force_field()
    except Exception as exc:
        raise RuntimeError(
            'Could not load the CHARMM36 force field '
            f'({"; ".join(FORCE_FIELD_FILES)}): {exc}') from exc
    platform, properties, device = select_platform(config.platform,
                                                   config.precision)
    return {'platform': platform.getName(), 'device': device,
            'properties': properties}


def estimate_disk_bytes(config, jobs, atoms_per_job=4000):
    """Approximate what the trajectories will cost on disk."""
    return int(len(jobs) * config.frames_expected * atoms_per_job
               * _BYTES_PER_FRAME_ATOM)


def check_disk_space(layout, config, jobs, atoms_per_job=4000):
    needed = estimate_disk_bytes(config, jobs, atoms_per_job)
    layout.root.mkdir(parents=True, exist_ok=True)
    free = shutil.disk_usage(layout.root).free
    if free < needed:
        raise RuntimeError(
            f'The trajectories need about {needed // 2**20} MiB but only '
            f'{free // 2**20} MiB is free under {layout.root}; lower '
            '--md-ns or raise --md-frame-ps')
    return needed, free


def select_jobs(designs, layout, config, *, ranked_rows=None):
    """Order the candidates to simulate, best-ranked first.

    Vina rank decides which candidates are worth the GPU time. When no
    ranking is available the stable site/sample order is used, so the
    selection is still reproducible.
    """
    order = {}
    if ranked_rows:
        for row in ranked_rows:
            try:
                key = (int(row['site']), int(row['sample']))
                order[key] = int(row['rank'])
            except (KeyError, TypeError, ValueError):
                continue

    jobs = []
    for design in designs:
        key = (design.site, design.sample)
        complex_pdb = layout.valid_complex_file(*key)
        if not complex_pdb.is_file():
            raise FileNotFoundError(
                f'{complex_pdb} is missing; run the pipeline far enough to '
                'publish the selected valid complexes first')
        jobs.append(MDJob(
            site=design.site, sample=design.sample,
            complex_pdb=complex_pdb,
            peptide_chain=design.peptide_chain,
            receptor_chains=tuple(design.receptor_chains),
            vina_rank=order.get(key, ''),
            peptide_sequence=getattr(design, 'sequence', '') or ''))

    ranked = [job for job in jobs if job.vina_rank != '']
    unranked = [job for job in jobs if job.vina_rank == '']
    ranked.sort(key=lambda job: job.vina_rank)
    unranked.sort(key=lambda job: (job.site, job.sample))
    ordered = ranked + unranked
    if config.top_n == 'all':
        return ordered
    return ordered[:config.top_n]


def _load_state(path):
    import json

    if not path.is_file():
        return {}
    try:
        return json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError):
        return {}


def _adopt(saved, config, digest, job, files):
    """Decide whether saved work may be continued.

    A protocol change makes the saved frames incomparable with the ones
    that would follow, so it is refused outright rather than mixed in.
    """
    if not saved:
        return {}
    if saved.get('signature') != config.signature():
        raise RuntimeError(
            f'{files["state"]} was written under a different MD protocol; '
            'use a fresh output prefix or restore the original settings')
    if saved.get('complex_sha256') not in ('', None, digest):
        raise RuntimeError(
            f'{files["state"]} describes a different structure for '
            f'{job.job_id}; use a fresh output prefix')
    return saved


def run_dynamics_stage(designs, layout, config, *, ranked_rows=None,
                       announce=print):
    """Simulate the selected candidates and publish their DCCMs.

    Returns ``(md_rows, dccm_rows, complete)``. ``complete`` is false when
    any run stopped short of the requested production length, which the
    caller reports through the pipeline's shortfall exit status.
    """
    import time

    layout = layout.resolved()
    jobs = select_jobs(designs, layout, config, ranked_rows=ranked_rows)
    if not jobs:
        return [], [], True

    with exclusive_lock(layout.md_lock_file,
                        f'Another MD process is using {layout.root}'):
        platform_info = select_platform(config.platform, config.precision)
        check_disk_space(layout, config, jobs)
        announce(f'Molecular dynamics on {len(jobs)} candidates: '
                 f'{config.production_ns:g} ns each after '
                 f'{config.equilibration_ns:g} ns equilibration, on '
                 f'{platform_info[0].getName()}'
                 + (f' ({platform_info[2]})' if platform_info[2] else ''))

        deadline = (time.monotonic() + config.deadline_hours * 3600
                    if config.deadline_hours else None)
        manifest, summaries, states = [], [], {}
        for job in jobs:
            files = layout.md_run_files(job.site, job.sample)
            files['state'].parent.mkdir(parents=True, exist_ok=True)
            digest = sha256(job.complex_pdb)
            saved = _adopt(_load_state(files['state']), config, digest, job,
                           files)
            state = saved or simulate.initial_state(
                job, config, platform_info, digest)
            state.update(platform=platform_info[0].getName(),
                         device=platform_info[2],
                         complex_sha256=digest)

            if state.get('status') == simulate.DONE:
                announce(f'{job.job_id}: already complete, skipping')
            else:
                try:
                    state = simulate.run_simulation(
                        job, config, files, platform_info, state,
                        deadline=deadline, announce=announce)
                except Exception as exc:
                    state.update(status=simulate.FAILED, error=str(exc))
                    atomic_json(files['state'], state)
                    announce(f'{job.job_id}: simulation failed: {exc}')
            states[job.job_id] = (job, files, state)
            manifest.append(records.manifest_row(job, config, state, files))

        _write(layout.md_manifest, records.MANIFEST_FIELDS, manifest)

        for job, files, state in states.values():
            summaries.append(_summarise(job, config, files, state, announce))
        _write(layout.md_summary, records.SUMMARY_FIELDS, summaries)

        dccm_rows = _analyse(states, layout, config, announce)

    complete = all(row['status'] == simulate.DONE for row in summaries)
    return summaries, dccm_rows, complete


def _write(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    atomic_csv(path, fields, rows)
    return path


def _save_matrix(path, matrix):
    """Publish an array the way every other artifact is published."""
    import numpy as np

    with atomic_path(path) as temporary:
        # np.save would append a second .npy to the temporary name.
        with temporary.open('wb') as handle:
            np.save(handle, matrix)
    return path


def _summarise(job, config, files, state, announce):
    diagnostics = {}
    if state.get('frames') and files['trajectory'].is_file():
        try:
            diagnostics = records.trajectory_diagnostics(
                files['trajectory_atoms'], files['trajectory'], job)
        except Exception as exc:
            announce(f'{job.job_id}: diagnostics unavailable: {exc}')
    temperature = records.mean_temperature(files['log'])
    row = records.summary_row(job, config, state, files, diagnostics)
    if temperature != '':
        row['mean_temperature_k'] = temperature
    if row.get('peptide_dissociated') is True:
        announce(f'{job.job_id}: the peptide lost contact with the receptor; '
                 'its cross-correlation does not describe a complex')
    return row


def _analyse(states, layout, config, announce):
    """Write one matrix pair per candidate, then the cohort comparison."""
    layout.dccm_dir.mkdir(parents=True, exist_ok=True)
    rows, receptor_matrices, receptor_labels = [], {}, {}
    axis_labels = None

    for job, files, state in states.values():
        if not state.get('frames') or not files['trajectory'].is_file():
            rows.append(_dccm_failure(
                job, config, 'no production frames were written'))
            continue
        try:
            matrices, frames_used = dccm_module.matrices_for_run(
                files['trajectory_atoms'], files['trajectory'],
                job.receptor_chains, discard=config.frames_discarded)
        except Exception as exc:
            announce(f'{job.job_id}: cross-correlation failed: {exc}')
            rows.append(_dccm_failure(job, config, str(exc)))
            continue

        for kind in DCCM_KINDS:
            matrix, labels = matrices[kind]
            matrix_path = _save_matrix(
                layout.dccm_file(job.site, job.sample, kind), matrix)
            plot_path = plots.write_heatmap(
                layout.dccm_plot(job.site, job.sample, kind), matrix, labels,
                f'{layout.prefix} {job.job_id} {kind} Cα DCCM')
            row = {
                'id': job.job_id, 'site': job.site, 'sample': job.sample,
                'vina_rank': job.vina_rank, 'kind': kind, 'status': 'ok',
                'error': '', 'frames_used': frames_used,
                'frames_discarded': config.frames_discarded,
                'discard_ns': config.dccm_discard_ns,
                'matrix': str(matrix_path), 'plot': str(plot_path),
                'difference_matrix': '', 'difference_plot': '',
            }
            row.update(dccm_module.matrix_statistics(matrix))
            rows.append(row)
            if kind == 'receptor':
                receptor_matrices[job.job_id] = matrix
                receptor_labels[job.job_id] = labels
                axis_labels = axis_labels or labels

    if axis_labels:
        _write(layout.dccm_residues,
               ('index', 'chain', 'resnum', 'icode', 'resname'),
               plots.axis_rows(axis_labels))
    _compare(rows, receptor_matrices, receptor_labels, layout, announce)
    _write(layout.dccm_summary, records.DCCM_FIELDS, rows)
    return rows


def _compare(rows, matrices, labels, layout, announce):
    """Difference every receptor map against the cohort mean.

    With no apo simulation the cohort mean is the only available
    reference, so these maps compare candidates with each other and say
    nothing about the unbound receptor.
    """
    import numpy as np

    if len(matrices) < 2:
        return
    try:
        axis = dccm_module.require_matching_labels(labels)
    except ValueError as exc:
        announce(str(exc))
        return

    mean = dccm_module.mean_matrix(list(matrices.values()))
    _save_matrix(layout.dccm_mean, mean)
    plots.write_heatmap(layout.dccm_mean_plot, mean, axis,
                        f'{layout.prefix} cohort mean receptor Cα DCCM '
                        f'({len(matrices)} candidates)')
    announce(f'Cohort mean receptor DCCM: {layout.dccm_mean}')

    by_id = {(row['id'], row['kind']): row for row in rows}
    for job_id, matrix in matrices.items():
        row = by_id.get((job_id, 'receptor'))
        if row is None:
            continue
        delta = np.asarray(matrix) - mean
        site, sample = row['site'], row['sample']
        delta_path = _save_matrix(
            layout.dccm_file(site, sample, 'receptor_delta'), delta)
        plot_path = plots.write_difference_heatmap(
            layout.dccm_plot(site, sample, 'receptor_delta'), delta, axis,
            f'{layout.prefix} {job_id} receptor Cα DCCM '
            '− cohort mean')
        row.update(difference_matrix=str(delta_path),
                   difference_plot=str(plot_path))
        row.update(dccm_module.difference_statistics(matrix, mean))


def _dccm_failure(job, config, error):
    row = {field: '' for field in records.DCCM_FIELDS}
    row.update(id=job.job_id, site=job.site, sample=job.sample,
               vina_rank=job.vina_rank, kind='', status='error', error=error,
               frames_discarded=config.frames_discarded,
               discard_ns=config.dccm_discard_ns)
    return row
