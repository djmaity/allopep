"""Run a real, very short simulation and prove the resume path works.

Not discovered by ``unittest``: it needs a usable OpenMM platform and a
real complex, so it runs on request like the other ``*_case.py`` scripts.

    conda run --no-capture-output -n allopep python tests/md_smoke_case.py \
        COMPLEX.pdb -c C -r A -r B

It simulates a few picoseconds, stops at a deadline mid-run, resumes, and
checks that the trajectory continued rather than restarted or gained a gap.
The unit tests stub the simulation out; this is the only check that the
OpenMM path, the checkpoint, and the DCD append agree with each other.
"""

import argparse
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from allopep.dynamics import dccm, records, simulate  # noqa: E402
from allopep.dynamics.models import MDConfig, MDJob  # noqa: E402
from allopep.dynamics.platforms import select_platform  # noqa: E402
from allopep.fileio import sha256  # noqa: E402


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('complex_pdb', type=Path)
    parser.add_argument('-c', '--chain', dest='peptide_chain', required=True)
    parser.add_argument('-r', '--receptor-chain', dest='receptor_chains',
                        action='append', required=True)
    parser.add_argument('--platform', default='auto')
    parser.add_argument('--keep', type=Path,
                        help='Keep the run directory here instead of a '
                             'temporary one')
    return parser.parse_args(argv)


def run_files(run_dir):
    return {
        'start_pdb': run_dir / 'complex_start.pdb',
        'trajectory': run_dir / 'trajectory.dcd',
        'trajectory_atoms': run_dir / 'trajectory_atoms.pdb',
        'checkpoint': run_dir / 'state.chk',
        'log': run_dir / 'md.log',
        'state': run_dir / 'run.json',
    }


def check(condition, message):
    if not condition:
        raise AssertionError(message)
    print(f'ok: {message}')


def main(argv=None):
    args = parse_args(argv)
    # Six picoseconds of production in 1 ps frames, checkpointed every frame
    # so a deadline can land between frames.
    config = MDConfig(production_ns=0.006, equilibration_ns=0.001,
                      frame_interval_ps=1.0, checkpoint_interval_ps=1.0,
                      platform=args.platform, deadline_hours=0.0)
    job = MDJob(site=1, sample=0, complex_pdb=args.complex_pdb,
                peptide_chain=args.peptide_chain,
                receptor_chains=tuple(args.receptor_chains))

    holder = tempfile.mkdtemp() if args.keep is None else None
    run_dir = Path(holder) if holder else args.keep
    run_dir.mkdir(parents=True, exist_ok=True)
    files = run_files(run_dir)
    try:
        platform_info = select_platform(config.platform, config.precision)
        print(f'platform: {platform_info[0].getName()} {platform_info[2]}')
        digest = sha256(args.complex_pdb)
        state = simulate.initial_state(job, config, platform_info, digest)

        # A deadline already in the past stops the run at its first
        # checkpoint, which is what an interrupted overnight run looks like.
        import time
        stopped = simulate.run_simulation(
            job, config, files, platform_info, state,
            deadline=time.monotonic() - 1.0, announce=print)
        check(stopped['status'] == simulate.INCOMPLETE,
              f'a passed deadline leaves the run resumable '
              f'(status {stopped["status"]})')
        check(files['checkpoint'].is_file(), 'a checkpoint was written')
        partial_frames = simulate.trajectory_frames(files['trajectory'])
        print(f'   frames after the interruption: {partial_frames}')

        resumed = simulate.run_simulation(
            job, config, files, platform_info, stopped, announce=print)
        check(resumed['status'] == simulate.DONE,
              f'the resumed run completed (status {resumed["status"]})')
        frames = simulate.trajectory_frames(files['trajectory'])
        check(frames == config.frames_expected,
              f'the trajectory holds exactly {config.frames_expected} '
              f'frames, not {frames}')
        check(resumed['frames'] == frames,
              'the recorded frame count matches the trajectory')

        # A killed run leaves frames the checkpoint does not know about.
        # Rewinding the recorded progress with the trajectory left intact
        # reproduces that exactly, so the resume must drop the extra frames
        # instead of appending a second copy after them.
        import json

        halfway = (config.frames_expected // 2) * config.steps_per_frame
        crashed = dict(resumed, status=simulate.RUNNING,
                       production_steps_done=halfway,
                       frames=halfway // config.steps_per_frame)
        files['state'].write_text(json.dumps(crashed), encoding='utf-8')
        repaired = simulate.run_simulation(
            job, config, files, platform_info, crashed, announce=print)
        check(repaired['status'] == simulate.DONE,
              'the run recovered from a checkpoint behind the trajectory')
        frames = simulate.trajectory_frames(files['trajectory'])
        check(frames == config.frames_expected,
              f'extra frames were dropped before appending: {frames} '
              f'frames, expected {config.frames_expected}')

        diagnostics = records.trajectory_diagnostics(
            files['trajectory_atoms'], files['trajectory'], job)
        print(f'   diagnostics: {diagnostics}')
        check(diagnostics['interface_contacts_last'] > 0,
              'the peptide is still in contact with the receptor')

        matrices, used = dccm.matrices_for_run(
            files['trajectory_atoms'], files['trajectory'],
            job.receptor_chains)
        check(used == frames, f'every frame was analysed ({used})')
        for kind, (matrix, labels) in matrices.items():
            size = matrix.shape[0]
            check(size == len(labels),
                  f'the {kind} matrix is {size}x{size} with {size} labels')
            check(abs(matrix.diagonal() - 1.0).max() < 1e-9,
                  f'the {kind} diagonal is unity')
            check(abs(matrix - matrix.T).max() < 1e-9,
                  f'the {kind} matrix is symmetric')
        receptor = matrices['receptor'][0].shape[0]
        complex_size = matrices['complex'][0].shape[0]
        check(complex_size > receptor,
              f'the complex matrix ({complex_size}) includes the peptide '
              f'that the receptor matrix ({receptor}) excludes')
        print('\nAll checks passed.')
    finally:
        if holder:
            shutil.rmtree(holder, ignore_errors=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
