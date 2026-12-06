"""Stage orchestration: cohort order, resume, refusal, and reports."""

import csv
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from allopep import dynamics
from allopep.dynamics import simulate
from allopep.dynamics.models import MDConfig
from allopep.layout import OutputLayout
from allopep.outputs import DesignOutput

PREFIX = 'target'
RECEPTOR_RESIDUES = 6
PEPTIDE_RESIDUES = 3
ATOM_NAMES = (('N', 'N'), ('CA', 'C'), ('C', 'C'), ('O', 'O'), ('CB', 'C'))


def _layout(root, prefix=PREFIX):
    return OutputLayout.at(Path(root), prefix)


def write_complex(path, *, receptor_chain='A', peptide_chain='B',
                  receptor_start=1):
    """Write a small two-chain complex as literal ATOM records."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines, serial = [], 1
    chains = ((receptor_chain, 'ALA', receptor_start, RECEPTOR_RESIDUES, 0.0),
              (peptide_chain, 'LEU', 1, PEPTIDE_RESIDUES, 6.0))
    for chain, resname, first, count, offset in chains:
        for index in range(count):
            resnum = first + index
            for atom, (name, element) in enumerate(ATOM_NAMES):
                x = offset + index * 3.8 + atom * 0.4
                y = offset + atom * 0.3
                z = index * 0.5
                lines.append(
                    f'ATOM  {serial:5d}  {name:<3s} {resname} {chain}'
                    f'{resnum:4d}    {x:8.3f}{y:8.3f}{z:8.3f}'
                    '  1.00  0.00          ' + element.rjust(2))
                serial += 1
    lines.append('END')
    path.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    return path


def write_trajectory(structure_pdb, dcd_path, frames=8, seed=5):
    """Fabricate a trajectory for the structure, as a real simulation would."""
    import prody

    structure = prody.parsePDB(str(structure_pdb))
    generator = np.random.default_rng(seed)
    coords = structure.getCoords()
    coordsets = np.stack([
        coords + generator.normal(scale=0.25, size=coords.shape)
        for _ in range(frames)])
    ensemble = prody.Ensemble('fake')
    ensemble.setCoords(coords)
    ensemble.addCoordset(coordsets)
    Path(dcd_path).parent.mkdir(parents=True, exist_ok=True)
    prody.writeDCD(str(dcd_path), ensemble)
    return frames


class FakePlatform:

    def __init__(self, name='CPU'):
        self._name = name

    def getName(self):
        return self._name


def fake_platform_info(name='CPU'):
    return (FakePlatform(name), {}, 'fake device')


def design(site=1, sample=0, *, peptide_chain='B', receptor_chains=('A',),
           sequence='LLL'):
    return DesignOutput(path=Path(f'site_{site}_peptide_{sample}.pdb'),
                        site=site, sample=sample, sequence=sequence,
                        peptide_chain=peptide_chain,
                        receptor_chains=receptor_chains)


def rows(path):
    with Path(path).open(newline='', encoding='utf-8') as handle:
        return list(csv.DictReader(handle))


class CohortTests(unittest.TestCase):
    """Which candidates are simulated, and in which order."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.layout = _layout(Path(self.temporary.name) / 'out')
        self.designs = [design(sample=sample) for sample in (10, 20, 30)]
        for item in self.designs:
            write_complex(self.layout.valid_complex_file(item.site,
                                                         item.sample))

    def test_vina_rank_decides_the_order(self):
        ranked = [{'rank': '3', 'site': '1', 'sample': '10'},
                  {'rank': '1', 'site': '1', 'sample': '30'},
                  {'rank': '2', 'site': '1', 'sample': '20'}]
        jobs = dynamics.select_jobs(self.designs, self.layout, MDConfig(),
                                    ranked_rows=ranked)
        self.assertEqual([job.sample for job in jobs], [30, 20, 10])
        self.assertEqual([job.vina_rank for job in jobs], [1, 2, 3])

    def test_top_n_keeps_the_best_ranked_candidates(self):
        ranked = [{'rank': '2', 'site': '1', 'sample': '10'},
                  {'rank': '1', 'site': '1', 'sample': '30'},
                  {'rank': '3', 'site': '1', 'sample': '20'}]
        jobs = dynamics.select_jobs(self.designs, self.layout,
                                    MDConfig(top_n=2), ranked_rows=ranked)
        self.assertEqual([job.sample for job in jobs], [30, 10])

    def test_all_keeps_every_candidate(self):
        jobs = dynamics.select_jobs(self.designs, self.layout,
                                    MDConfig(top_n='all'))
        self.assertEqual(len(jobs), 3)

    def test_unranked_candidates_keep_a_stable_order(self):
        jobs = dynamics.select_jobs(self.designs, self.layout,
                                    MDConfig(top_n='all'), ranked_rows=[])
        self.assertEqual([job.sample for job in jobs], [10, 20, 30])

    def test_ranked_candidates_precede_unranked_ones(self):
        ranked = [{'rank': '1', 'site': '1', 'sample': '30'}]
        jobs = dynamics.select_jobs(self.designs, self.layout,
                                    MDConfig(top_n='all'),
                                    ranked_rows=ranked)
        self.assertEqual([job.sample for job in jobs], [30, 10, 20])

    def test_a_missing_complex_is_reported(self):
        self.layout.valid_complex_file(1, 20).unlink()
        with self.assertRaises(FileNotFoundError) as caught:
            dynamics.select_jobs(self.designs, self.layout, MDConfig())
        self.assertIn('site_1_peptide_20', str(caught.exception))


class StageTests(unittest.TestCase):
    """The stage end to end, with the simulation itself stubbed out."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.layout = _layout(Path(self.temporary.name) / 'out')
        self.designs = [design(sample=sample) for sample in (1, 2)]
        for item in self.designs:
            write_complex(self.layout.valid_complex_file(item.site,
                                                         item.sample))
        self.config = MDConfig(production_ns=0.08, equilibration_ns=0.0,
                               frame_interval_ps=10.0, top_n='all')
        self.simulated = []

    def _simulate(self, job, config, files, platform_info, state, **kwargs):
        """Stand in for OpenMM: assert the contract, then fabricate output."""
        self.simulated.append(job.job_id)
        self.assertEqual(files['trajectory'].parent,
                         self.layout.resolved().md_run_dir(job.site,
                                                           job.sample))
        self.assertEqual(platform_info[0].getName(), 'CPU')
        write_complex(files['trajectory_atoms'],
                      receptor_chain=job.receptor_chains[0],
                      peptide_chain=job.peptide_chain)
        frames = write_trajectory(files['trajectory_atoms'],
                                  files['trajectory'],
                                  seed=job.sample)
        state = dict(state, status=simulate.DONE, frames=frames,
                     production_steps_done=config.production_steps,
                     wall_seconds=12.0, solvated_atoms=5000,
                     trajectory_atoms=45)
        files['state'].parent.mkdir(parents=True, exist_ok=True)
        files['state'].write_text(json.dumps(state), encoding='utf-8')
        return state

    def run_stage(self, config=None, designs=None):
        with patch('allopep.dynamics.select_platform',
                   return_value=fake_platform_info()), \
             patch('allopep.dynamics.simulate.run_simulation',
                   side_effect=self._simulate):
            return dynamics.run_dynamics_stage(
                designs or self.designs, self.layout, config or self.config,
                announce=lambda message: None)

    def test_the_stage_publishes_every_report(self):
        summaries, dccm_rows, complete = self.run_stage()
        self.assertTrue(complete)
        self.assertEqual(self.simulated,
                         ['site_1_sample_1', 'site_1_sample_2'])
        self.assertEqual(len(summaries), 2)
        self.assertTrue(self.layout.md_manifest.is_file())
        self.assertTrue(self.layout.md_summary.is_file())
        self.assertTrue(self.layout.dccm_summary.is_file())
        self.assertTrue(self.layout.dccm_residues.is_file())

        manifest = rows(self.layout.md_manifest)
        self.assertEqual({row['id'] for row in manifest},
                         {'site_1_sample_1', 'site_1_sample_2'})
        self.assertEqual({row['signature'] for row in manifest},
                         {self.config.signature()})
        self.assertEqual({row['protocol_id'] for row in manifest},
                         {dynamics.PROTOCOL_ID})

        kinds = {(row['id'], row['kind']) for row in dccm_rows}
        self.assertEqual(kinds, {('site_1_sample_1', 'complex'),
                                 ('site_1_sample_1', 'receptor'),
                                 ('site_1_sample_2', 'complex'),
                                 ('site_1_sample_2', 'receptor')})
        self.assertTrue(all(row['status'] == 'ok' for row in dccm_rows))

    def test_matrices_have_the_expected_shape_and_diagonal(self):
        self.run_stage()
        receptor = np.load(self.layout.resolved().dccm_file(1, 1, 'receptor'))
        complex_matrix = np.load(
            self.layout.resolved().dccm_file(1, 1, 'complex'))
        self.assertEqual(receptor.shape, (RECEPTOR_RESIDUES,) * 2)
        self.assertEqual(complex_matrix.shape,
                         (RECEPTOR_RESIDUES + PEPTIDE_RESIDUES,) * 2)
        np.testing.assert_allclose(np.diag(receptor),
                                   np.ones(RECEPTOR_RESIDUES), atol=1e-12)

    def test_plots_and_difference_maps_are_written(self):
        _, dccm_rows, _ = self.run_stage()
        layout = self.layout.resolved()
        self.assertTrue(layout.dccm_plot(1, 1, 'receptor').is_file())
        self.assertTrue(layout.dccm_mean.is_file())
        self.assertTrue(layout.dccm_mean_plot.is_file())
        receptor_rows = [row for row in dccm_rows
                         if row['kind'] == 'receptor']
        for row in receptor_rows:
            self.assertTrue(Path(row['difference_matrix']).is_file())
            self.assertTrue(Path(row['difference_plot']).is_file())
            self.assertIn('mean_absolute_difference', row)
        mean = np.load(layout.dccm_mean)
        self.assertEqual(mean.shape, (RECEPTOR_RESIDUES,) * 2)

    def test_the_residue_axis_describes_the_receptor(self):
        self.run_stage()
        axis = rows(self.layout.dccm_residues)
        self.assertEqual(len(axis), RECEPTOR_RESIDUES)
        self.assertEqual({row['chain'] for row in axis}, {'A'})
        self.assertEqual([row['resnum'] for row in axis],
                         [str(number) for number in range(1, 7)])

    def test_a_completed_run_is_not_repeated(self):
        self.run_stage()
        self.simulated.clear()
        summaries, _, complete = self.run_stage()
        self.assertEqual(self.simulated, [])
        self.assertTrue(complete)
        self.assertEqual(len(summaries), 2)

    def test_an_altered_protocol_is_refused(self):
        self.run_stage()
        changed = MDConfig(production_ns=0.08, equilibration_ns=0.0,
                           frame_interval_ps=10.0, top_n='all',
                           temperature_k=310.0)
        with self.assertRaises(RuntimeError) as caught:
            self.run_stage(config=changed)
        self.assertIn('different MD protocol', str(caught.exception))

    def test_an_altered_structure_is_refused(self):
        self.run_stage()
        write_complex(self.layout.valid_complex_file(1, 1), receptor_start=20)
        with self.assertRaises(RuntimeError) as caught:
            self.run_stage()
        self.assertIn('different structure', str(caught.exception))

    def test_an_incomplete_run_reports_a_shortfall(self):
        def short(job, config, files, platform_info, state, **kwargs):
            state = self._simulate(job, config, files, platform_info, state)
            state['status'] = simulate.INCOMPLETE
            state['production_steps_done'] = config.production_steps // 2
            files['state'].write_text(json.dumps(state), encoding='utf-8')
            return state

        with patch('allopep.dynamics.select_platform',
                   return_value=fake_platform_info()), \
             patch('allopep.dynamics.simulate.run_simulation',
                   side_effect=short):
            summaries, _, complete = dynamics.run_dynamics_stage(
                self.designs, self.layout, self.config,
                announce=lambda message: None)
        self.assertFalse(complete)
        self.assertEqual({row['status'] for row in summaries},
                         {simulate.INCOMPLETE})
        self.assertEqual({row['production_ns_completed'] for row in summaries},
                         {round(self.config.production_ns / 2, 4)})

    def test_a_failed_simulation_is_recorded_not_raised(self):
        def explode(job, config, files, platform_info, state, **kwargs):
            raise RuntimeError('particle position is NaN')

        with patch('allopep.dynamics.select_platform',
                   return_value=fake_platform_info()), \
             patch('allopep.dynamics.simulate.run_simulation',
                   side_effect=explode):
            summaries, dccm_rows, complete = dynamics.run_dynamics_stage(
                self.designs, self.layout, self.config,
                announce=lambda message: None)
        self.assertFalse(complete)
        self.assertEqual({row['status'] for row in summaries}, {'error'})
        self.assertTrue(all('NaN' in row['error'] for row in summaries))
        self.assertEqual({row['status'] for row in dccm_rows}, {'error'})

    def test_differing_receptors_block_the_difference_maps_only(self):
        """Per-candidate matrices still land; the comparison is withheld."""
        def mismatched(job, config, files, platform_info, state, **kwargs):
            start = 1 if job.sample == 1 else 50
            write_complex(files['trajectory_atoms'],
                          receptor_chain=job.receptor_chains[0],
                          peptide_chain=job.peptide_chain,
                          receptor_start=start)
            frames = write_trajectory(files['trajectory_atoms'],
                                      files['trajectory'], seed=job.sample)
            state = dict(state, status=simulate.DONE, frames=frames,
                         production_steps_done=config.production_steps,
                         wall_seconds=1.0)
            files['state'].parent.mkdir(parents=True, exist_ok=True)
            files['state'].write_text(json.dumps(state), encoding='utf-8')
            return state

        announced = []
        with patch('allopep.dynamics.select_platform',
                   return_value=fake_platform_info()), \
             patch('allopep.dynamics.simulate.run_simulation',
                   side_effect=mismatched):
            _, dccm_rows, _ = dynamics.run_dynamics_stage(
                self.designs, self.layout, self.config,
                announce=announced.append)
        self.assertTrue(all(row['status'] == 'ok' for row in dccm_rows))
        self.assertTrue(self.layout.resolved()
                        .dccm_file(1, 1, 'receptor').is_file())
        self.assertFalse(self.layout.resolved().dccm_mean.is_file())
        self.assertTrue(any('Receptor residues differ' in message
                            for message in announced))
        for row in dccm_rows:
            self.assertEqual(row['difference_matrix'], '')

    def test_discarded_frames_are_recorded(self):
        config = MDConfig(production_ns=0.08, equilibration_ns=0.0,
                          frame_interval_ps=10.0, top_n='all',
                          dccm_discard_ns=0.02)
        _, dccm_rows, _ = self.run_stage(config=config)
        self.assertEqual({row['frames_discarded'] for row in dccm_rows}, {2})
        self.assertEqual({row['frames_used'] for row in dccm_rows}, {6})

    def test_no_candidates_is_not_an_error(self):
        summaries, dccm_rows, complete = dynamics.run_dynamics_stage(
            [], self.layout, self.config, announce=lambda message: None)
        self.assertEqual((summaries, dccm_rows, complete), ([], [], True))


class DiagnosticsTests(unittest.TestCase):
    """The checks that say whether a matrix describes a complex."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.structure = write_complex(self.root / 'atoms.pdb')
        self.job = type('Job', (), {
            'receptor_chains': ('A',), 'peptide_chain': 'B',
            'job_id': 'site_1_sample_1'})()

    def test_a_bound_peptide_is_not_flagged(self):
        from allopep.dynamics import records

        write_trajectory(self.structure, self.root / 'traj.dcd')
        diagnostics = records.trajectory_diagnostics(
            self.structure, self.root / 'traj.dcd', self.job)
        self.assertFalse(diagnostics['peptide_dissociated'])
        self.assertGreater(diagnostics['interface_contacts_first'], 0)
        self.assertLess(diagnostics['receptor_ca_rmsd_mean_a'], 2.0)

    def test_a_departed_peptide_is_flagged(self):
        import prody

        from allopep.dynamics import records

        structure = prody.parsePDB(str(self.structure))
        coords = structure.getCoords()
        peptide = structure.select('chain B').getIndices()
        frames = []
        for step in range(6):
            frame = coords.copy()
            # Walk the peptide away until no contact can remain.
            frame[peptide] += np.array([0.0, 0.0, step * 12.0])
            frames.append(frame)
        ensemble = prody.Ensemble('departing')
        ensemble.setCoords(coords)
        ensemble.addCoordset(np.stack(frames))
        prody.writeDCD(str(self.root / 'gone.dcd'), ensemble)

        diagnostics = records.trajectory_diagnostics(
            self.structure, self.root / 'gone.dcd', self.job)
        self.assertTrue(diagnostics['peptide_dissociated'])
        self.assertEqual(diagnostics['interface_contacts_last'], 0)
        self.assertGreater(diagnostics['peptide_com_drift_a'], 10.0)

    def test_a_missing_chain_is_reported(self):
        from allopep.dynamics import records

        write_trajectory(self.structure, self.root / 'traj.dcd')
        job = type('Job', (), {
            'receptor_chains': ('A',), 'peptide_chain': 'Z',
            'job_id': 'site_1_sample_1'})()
        with self.assertRaises(RuntimeError):
            records.trajectory_diagnostics(
                self.structure, self.root / 'traj.dcd', job)


class TrajectoryFileTests(unittest.TestCase):
    """Frames written after the last checkpoint must not survive a resume."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.structure = write_complex(self.root / 'atoms.pdb')
        self.trajectory = self.root / 'trajectory.dcd'
        write_trajectory(self.structure, self.trajectory, frames=10)

    def test_frames_are_counted(self):
        self.assertEqual(simulate.trajectory_frames(self.trajectory), 10)

    def test_a_missing_trajectory_counts_as_empty(self):
        self.assertEqual(
            simulate.trajectory_frames(self.root / 'absent.dcd'), 0)

    def test_extra_frames_are_dropped(self):
        import prody

        original = prody.parseDCD(str(self.trajectory)).getCoordsets()
        self.assertEqual(simulate.truncate_trajectory(self.trajectory, 4), 4)
        self.assertEqual(simulate.trajectory_frames(self.trajectory), 4)
        kept = prody.parseDCD(str(self.trajectory)).getCoordsets()
        # The surviving frames are the original ones, unaltered.
        np.testing.assert_allclose(kept, original[:4], atol=1e-3)

    def test_a_shorter_trajectory_is_left_alone(self):
        self.assertEqual(simulate.truncate_trajectory(self.trajectory, 20), 10)
        self.assertEqual(simulate.trajectory_frames(self.trajectory), 10)

    def test_truncation_leaves_no_temporary_behind(self):
        simulate.truncate_trajectory(self.trajectory, 3)
        self.assertEqual(sorted(path.name for path in self.root.iterdir()),
                         ['atoms.pdb', 'trajectory.dcd'])


class CommandLineTests(unittest.TestCase):
    """Wiring: when the stage runs, and what stops it running."""

    def test_the_stage_is_off_by_default(self):
        from allopep.cli import main

        with patch('allopep.cli.check_vina_dependencies'), \
             patch('allopep.cli.check_md_dependencies') as check, \
             patch('allopep.cli.require_resume'), \
             patch('allopep.cli.run_dynamics') as stage, \
             patch('allopep.cli.prepare_input_pdb',
                   side_effect=FileNotFoundError), \
             self.assertRaises(FileNotFoundError):
            main(['target.pdb'])
        check.assert_not_called()
        stage.assert_not_called()

    def test_dependencies_are_checked_before_any_simulation(self):
        """Days of GPU time must not start behind a missing package."""
        from allopep.cli import main

        with patch('allopep.cli.check_vina_dependencies'), \
             patch('allopep.cli.check_md_dependencies',
                   side_effect=RuntimeError('openmm missing')), \
             patch('allopep.cli.prepare_input_pdb') as prepare, \
             patch('allopep.cli.gaps.run_gaps') as run_gaps, \
             self.assertRaisesRegex(RuntimeError, 'openmm missing'):
            main(['target.pdb', '--md'])
        prepare.assert_not_called()
        run_gaps.assert_not_called()

    def test_md_existing_neither_designs_nor_rescores(self):
        from allopep.cli import main

        with tempfile.TemporaryDirectory() as directory:
            layout = _layout(Path(directory) / 'target_output')
            self._write_peptide_table(layout)
            with patch('allopep.cli.check_vina_dependencies') as vina, \
                 patch('allopep.cli.check_md_dependencies'), \
                 patch('allopep.cli.run_dynamics',
                       return_value=True) as stage, \
                 patch('allopep.cli.gaps.run_gaps') as run_gaps:
                status = main(['target.pdb', '-o', directory, '--md-existing'])
            self.assertEqual(status, 0)
            vina.assert_not_called()
            run_gaps.assert_not_called()
            designs = stage.call_args.args[0]
            self.assertEqual([(item.site, item.sample) for item in designs],
                             [(1, 4), (2, 7)])
            self.assertEqual(designs[0].receptor_chains, ('A', 'B'))
            self.assertEqual(designs[0].peptide_chain, 'C')

    def test_an_incomplete_cohort_exits_with_the_shortfall_status(self):
        from allopep.cli import main

        with tempfile.TemporaryDirectory() as directory:
            layout = _layout(Path(directory) / 'target_output')
            self._write_peptide_table(layout)
            with patch('allopep.cli.check_md_dependencies'), \
                 patch('allopep.cli.run_dynamics', return_value=False):
                status = main(['target.pdb', '-o', directory, '--md-existing'])
        self.assertEqual(status, 2)

    def test_md_existing_without_a_peptide_table_is_actionable(self):
        from allopep.cli import main

        with tempfile.TemporaryDirectory() as directory, \
             patch('allopep.cli.check_md_dependencies'), \
             self.assertRaisesRegex(FileNotFoundError, 'peptide table'):
            main(['target.pdb', '-o', directory, '--md-existing'])

    def test_md_existing_excludes_candidates_that_failed_validation(self):
        from allopep.cli import load_selected_designs

        with tempfile.TemporaryDirectory() as directory:
            layout = _layout(Path(directory) / 'target_output')
            self._write_peptide_table(layout, include_invalid=True)
            designs = load_selected_designs(layout)
        self.assertEqual([(item.site, item.sample) for item in designs],
                         [(1, 4), (2, 7)])

    def test_the_reuse_modes_stay_mutually_exclusive(self):
        for option in ('-v', '-R', '--resume'):
            with self.subTest(option=option), self.assertRaises(SystemExit):
                from allopep.cli import parse_args
                parse_args(['target.pdb', option, '--md-existing'])

    def test_md_options_reach_the_protocol(self):
        from allopep.cli import md_config, parse_args

        args = parse_args(['target.pdb', '--md', '--md-ns', '25',
                           '--md-equilibration-ns', '5',
                           '--md-frame-ps', '10', '--md-timestep-fs', '2',
                           '--md-platform', 'CPU', '--md-seed', '42',
                           '--md-top-n', 'all', '--dccm-discard-ns', '5',
                           '--md-deadline-hours', '1.5'])
        config = md_config(args)
        self.assertEqual(
            (config.production_ns, config.equilibration_ns,
             config.frame_interval_ps, config.timestep_fs, config.platform,
             config.seed, config.top_n, config.dccm_discard_ns,
             config.deadline_hours),
            (25.0, 5.0, 10.0, 2.0, 'CPU', 42, 'all', 5.0, 1.5))

    def test_an_impossible_protocol_fails_before_any_stage(self):
        from allopep.cli import main

        with patch('allopep.cli.check_vina_dependencies') as vina, \
             patch('allopep.cli.prepare_input_pdb') as prepare, \
             self.assertRaises(ValueError):
            main(['target.pdb', '--md', '--md-ns', '0'])
        vina.assert_not_called()
        prepare.assert_not_called()

    @staticmethod
    def _write_peptide_table(layout, include_invalid=False):
        from allopep.fileio import atomic_csv
        from allopep.peptide_exports import FIELDS

        entries = [(1, 4, 'valid'), (2, 7, 'valid')]
        if include_invalid:
            entries.append((2, 9, 'invalid'))
        table = []
        for site, sample, status in entries:
            write_complex(layout.valid_complex_file(site, sample),
                          receptor_chain='A', peptide_chain='C')
            table.append({
                'site': site, 'sample': sample, 'peptide_chain': 'C',
                'receptor_chains': 'A;B', 'peptide_sequence': 'LQAFLV',
                'validation_status': status,
            })
        atomic_csv(layout.peptides_csv, FIELDS, table)


class DiskTests(unittest.TestCase):

    def test_a_short_disk_is_refused_before_simulating(self):
        with tempfile.TemporaryDirectory() as directory:
            layout = _layout(Path(directory) / 'out')
            config = MDConfig(production_ns=1000.0, frame_interval_ps=0.1)
            jobs = [object()] * 50
            with self.assertRaises(RuntimeError) as caught:
                dynamics.check_disk_space(layout, config, jobs)
            self.assertIn('--md-frame-ps', str(caught.exception))

    def test_a_modest_cohort_fits(self):
        with tempfile.TemporaryDirectory() as directory:
            layout = _layout(Path(directory) / 'out')
            needed, free = dynamics.check_disk_space(
                layout, MDConfig(production_ns=1.0), [object()])
            self.assertGreater(free, needed)


if __name__ == '__main__':
    unittest.main()
