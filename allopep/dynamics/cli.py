"""Simulate one supplied complex and write its cross-correlation matrices.

The pipeline stage simulates a selected cohort; this entry point does the
same work for a single complex given on the command line, so a protocol can
be tried on one structure before days are committed to ten.
"""

import sys
from pathlib import Path

from .models import DCCM_KINDS, PLATFORM_CHOICES, PRECISION_CHOICES, MDConfig


def argument_parser(argv=None):
    import argparse

    parser = argparse.ArgumentParser(
        prog='python -m allopep.dynamics',
        description='Run explicit-solvent MD on one protein-peptide complex '
                    'and write C-alpha dynamic cross-correlation matrices.')
    parser.add_argument('complex_pdb', type=Path, metavar='COMPLEX_PDB',
                        help='PDB containing both receptor and peptide')
    parser.add_argument('-c', '--chain', dest='peptide_chain', required=True,
                        help='Peptide chain in the combined structure')
    parser.add_argument('-r', '--receptor-chain', dest='receptor_chains',
                        action='append', required=True,
                        help='Receptor chain; repeat for multiple chains')
    parser.add_argument('-d', '--run-dir', type=Path, required=True,
                        help='Directory for the trajectory, checkpoint and '
                             'matrices')

    protocol = parser.add_argument_group('protocol')
    protocol.add_argument('--ns', type=float, default=100.0,
                          help='Production length in nanoseconds '
                               '(default: 100)')
    protocol.add_argument('--equilibration-ns', type=float, default=10.0,
                          help='Equilibration length, not analysed '
                               '(default: 10)')
    protocol.add_argument('--frame-ps', type=float, default=20.0,
                          help='Trajectory frame interval in picoseconds '
                               '(default: 20)')
    protocol.add_argument('--timestep-fs', type=float, default=4.0,
                          help='Integration timestep in femtoseconds; 4 fs '
                               'relies on hydrogen mass repartitioning '
                               '(default: 4)')
    protocol.add_argument('--temperature', type=float, default=300.0,
                          help='Thermostat temperature in kelvin '
                               '(default: 300)')
    protocol.add_argument('--platform', choices=PLATFORM_CHOICES,
                          default='auto',
                          help='OpenMM platform (default: auto, fastest '
                               'usable)')
    protocol.add_argument('--precision', choices=PRECISION_CHOICES,
                          default='mixed',
                          help='GPU precision (default: mixed)')
    protocol.add_argument('--seed', type=int, default=0,
                          help='Integrator and velocity seed (default: 0)')
    protocol.add_argument('--deadline-hours', type=float, default=0.0,
                          help='Stop at a checkpoint after this many hours '
                               'and leave the run resumable (default: no '
                               'limit)')
    protocol.add_argument('--discard-ns', type=float, default=0.0,
                          help='Extra production time excluded from the '
                               'matrices (default: 0)')
    return parser.parse_args(argv)


def config_from_args(args):
    return MDConfig(
        production_ns=args.ns, equilibration_ns=args.equilibration_ns,
        frame_interval_ps=args.frame_ps, timestep_fs=args.timestep_fs,
        temperature_k=args.temperature, platform=args.platform,
        precision=args.precision, seed=args.seed,
        deadline_hours=args.deadline_hours, dccm_discard_ns=args.discard_ns)


def main(argv=None):
    args = argument_parser(argv)
    try:
        from ..fileio import sha256
        from . import dccm as dccm_module
        from . import plots, records, simulate
        from .models import MDJob
        from .platforms import select_platform

        config = config_from_args(args)
        job = MDJob(site=1, sample=0, complex_pdb=args.complex_pdb,
                    peptide_chain=args.peptide_chain,
                    receptor_chains=tuple(args.receptor_chains))
        run_dir = args.run_dir
        run_dir.mkdir(parents=True, exist_ok=True)
        files = {
            'start_pdb': run_dir / 'complex_start.pdb',
            'trajectory': run_dir / 'trajectory.dcd',
            'trajectory_atoms': run_dir / 'trajectory_atoms.pdb',
            'checkpoint': run_dir / 'state.chk',
            'log': run_dir / 'md.log',
            'state': run_dir / 'run.json',
        }
        platform_info = select_platform(config.platform, config.precision)
        print(f'Platform: {platform_info[0].getName()} {platform_info[2]}')
        state = simulate.initial_state(job, config, platform_info,
                                       sha256(args.complex_pdb))
        state = simulate.run_simulation(job, config, files, platform_info,
                                        state, announce=print)
        print(f'Status: {state["status"]}, frames: {state.get("frames", 0)}')
        if not state.get('frames'):
            print('No frames were written, so no matrix was computed.',
                  file=sys.stderr)
            return 1

        diagnostics = records.trajectory_diagnostics(
            files['trajectory_atoms'], files['trajectory'], job)
        if diagnostics.get('peptide_dissociated'):
            print('Warning: the peptide lost contact with the receptor; the '
                  'matrices below do not describe a complex.',
                  file=sys.stderr)
        matrices, frames_used = dccm_module.matrices_for_run(
            files['trajectory_atoms'], files['trajectory'],
            job.receptor_chains, discard=config.frames_discarded)
        import numpy as np

        for kind in DCCM_KINDS:
            matrix, labels = matrices[kind]
            matrix_path = run_dir / f'dccm_{kind}.npy'
            with matrix_path.open('wb') as handle:
                np.save(handle, matrix)
            plot_path = plots.write_heatmap(
                run_dir / f'dccm_{kind}.png', matrix, labels,
                f'{args.complex_pdb.stem} {kind} Cα DCCM '
                f'({frames_used} frames)')
            print(f'{kind}: {matrix_path} and {plot_path}')
        if state['status'] != simulate.DONE:
            return 2
    except (OSError, RuntimeError, ValueError, FileNotFoundError) as exc:
        print(f'allopep.dynamics: error: {exc}', file=sys.stderr)
        return 1
    return 0
