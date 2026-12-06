"""Cross-correlation numerics, axis identity, and settings validation."""

import unittest

import numpy as np

from allopep.dynamics import dccm
from allopep.dynamics.models import MDConfig


def labels(keys):
    return [{'chain': chain, 'resnum': number, 'icode': '', 'resname': name}
            for chain, number, name in keys]


class CrossCorrelationTests(unittest.TestCase):

    def test_identical_motion_is_perfectly_correlated(self):
        displacement = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0],
                                 [-1.0, 0.0, 0.0], [0.5, 0.0, 0.0]])
        coords = np.stack([
            np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]) + shift
            for shift in displacement])
        matrix = dccm.cross_correlation(coords)
        np.testing.assert_allclose(matrix, np.ones((2, 2)), atol=1e-12)

    def test_opposed_motion_is_perfectly_anticorrelated(self):
        frames = []
        for shift in (-1.0, -0.25, 0.5, 1.0):
            frames.append(np.array([[shift, 0.0, 0.0],
                                    [10.0 - shift, 0.0, 0.0]]))
        matrix = dccm.cross_correlation(np.stack(frames))
        self.assertAlmostEqual(matrix[0, 1], -1.0, places=12)
        self.assertAlmostEqual(matrix[0, 0], 1.0, places=12)

    def test_orthogonal_motion_is_uncorrelated(self):
        frames = []
        for first, second in ((1.0, 1.0), (1.0, -1.0),
                              (-1.0, 1.0), (-1.0, -1.0)):
            frames.append(np.array([[first, 0.0, 0.0],
                                    [10.0, second, 0.0]]))
        matrix = dccm.cross_correlation(np.stack(frames))
        self.assertAlmostEqual(matrix[0, 1], 0.0, places=12)

    def test_matrix_is_symmetric_with_a_unit_diagonal(self):
        generator = np.random.default_rng(7)
        coords = generator.normal(size=(200, 12, 3))
        matrix = dccm.cross_correlation(coords)
        np.testing.assert_allclose(matrix, matrix.T, atol=1e-12)
        np.testing.assert_allclose(np.diag(matrix), np.ones(12), atol=1e-12)
        self.assertTrue(np.all(matrix >= -1.0) and np.all(matrix <= 1.0))

    def test_matches_prody_mode_based_cross_correlation(self):
        """ProDy computes the same matrix from a full-rank PCA.

        ``calcCrossCorr`` only accepts normal modes, so this is the
        independent check that the trajectory form implemented here is the
        same quantity ProDy would report.
        """
        import prody

        generator = np.random.default_rng(11)
        residues = 8
        # Correlated motion, so the comparison is not against noise alone.
        shared = generator.normal(size=(300, 1, 3))
        coords = (generator.normal(size=(300, residues, 3)) * 0.4
                  + shared + np.arange(residues)[None, :, None] * 5.0)

        ensemble = prody.Ensemble('test')
        ensemble.setCoords(coords[0])
        ensemble.addCoordset(coords)
        pca = prody.PCA('test')
        pca.buildCovariance(ensemble)
        pca.calcModes(n_modes='all')
        expected = prody.calcCrossCorr(pca)

        ours = dccm.cross_correlation(ensemble.getCoordsets())
        np.testing.assert_allclose(ours, expected, atol=1e-6)

    def test_a_single_frame_is_refused(self):
        with self.assertRaises(ValueError):
            dccm.cross_correlation(np.zeros((1, 4, 3)))

    def test_a_motionless_residue_is_refused(self):
        coords = np.zeros((5, 3, 3))
        coords[:, 0, 0] = [0.0, 1.0, 2.0, 3.0, 4.0]
        coords[:, 1, 0] = [0.0, -1.0, -2.0, -3.0, -4.0]
        with self.assertRaises(ValueError) as caught:
            dccm.cross_correlation(coords)
        self.assertIn('does not move', str(caught.exception))

    def test_superposition_removes_rigid_body_motion(self):
        generator = np.random.default_rng(3)
        reference = generator.normal(size=(10, 3)) * 5.0
        angle = 0.7
        rotation = np.array([[np.cos(angle), -np.sin(angle), 0.0],
                             [np.sin(angle), np.cos(angle), 0.0],
                             [0.0, 0.0, 1.0]])
        frames = np.stack([reference,
                           reference @ rotation.T + np.array([3.0, -2.0, 1.0]),
                           reference @ rotation + np.array([-4.0, 1.0, 0.5])])
        aligned = dccm.superpose(frames)
        for frame in aligned:
            np.testing.assert_allclose(frame, reference, atol=1e-8)


class AxisTests(unittest.TestCase):

    def test_matching_axes_return_the_shared_labels(self):
        axis = labels([('A', 1, 'MET'), ('A', 2, 'LYS')])
        shared = dccm.require_matching_labels({'a': axis, 'b': list(axis)})
        self.assertEqual([dccm.label_key(entry) for entry in shared],
                         [dccm.label_key(entry) for entry in axis])

    def test_differing_axes_are_refused(self):
        first = labels([('A', 1, 'MET'), ('A', 2, 'LYS')])
        second = labels([('A', 1, 'MET'), ('A', 3, 'LYS')])
        with self.assertRaises(ValueError) as caught:
            dccm.require_matching_labels({'first': first, 'second': second})
        message = str(caught.exception)
        self.assertIn('Receptor residues differ', message)
        self.assertIn('second', message)

    def test_receptor_selection_names_every_chain(self):
        self.assertEqual(dccm.receptor_selection(('B', 'A')),
                         'name CA and chain A B')


class StatisticsTests(unittest.TestCase):

    def test_statistics_ignore_the_diagonal(self):
        matrix = np.array([[1.0, 0.8, -0.2],
                           [0.8, 1.0, 0.1],
                           [-0.2, 0.1, 1.0]])
        stats = dccm.matrix_statistics(matrix)
        self.assertEqual(stats['residues'], 3)
        self.assertAlmostEqual(stats['max_correlation'], 0.8)
        self.assertAlmostEqual(stats['min_correlation'], -0.2)
        # Two of six off-diagonal entries exceed 0.5 in absolute value.
        self.assertAlmostEqual(stats['fraction_above_0.5'], 2 / 6, places=6)

    def test_mean_matrix_averages_elementwise(self):
        mean = dccm.mean_matrix([np.full((2, 2), 1.0), np.full((2, 2), 3.0)])
        np.testing.assert_allclose(mean, np.full((2, 2), 2.0))

    def test_difference_statistics_use_absolute_change(self):
        matrix = np.array([[1.0, 0.5], [0.5, 1.0]])
        reference = np.array([[1.0, 0.2], [0.2, 1.0]])
        stats = dccm.difference_statistics(matrix, reference)
        self.assertAlmostEqual(stats['mean_absolute_difference'], 0.3)
        self.assertAlmostEqual(stats['max_absolute_difference'], 0.3)


class ConfigTests(unittest.TestCase):

    def test_frame_arithmetic_is_exact(self):
        config = MDConfig(production_ns=1.0, equilibration_ns=0.1,
                          timestep_fs=4.0, frame_interval_ps=20.0,
                          checkpoint_interval_ps=100.0)
        self.assertEqual(config.steps_per_frame, 5000)
        self.assertEqual(config.frames_expected, 50)
        self.assertEqual(config.production_steps, 250000)
        self.assertEqual(config.equilibration_steps, 25000)
        self.assertAlmostEqual(config.nanoseconds(250000), 1.0)

    def test_checkpoints_land_on_frame_boundaries(self):
        config = MDConfig(production_ns=1.0, frame_interval_ps=20.0,
                          checkpoint_interval_ps=55.0)
        self.assertEqual(config.steps_per_checkpoint % config.steps_per_frame,
                         0)

    def test_discarded_frames_follow_the_discard_time(self):
        config = MDConfig(production_ns=10.0, dccm_discard_ns=2.0,
                          frame_interval_ps=20.0)
        self.assertEqual(config.frames_discarded, 100)
        self.assertEqual(config.frames_expected, 500)

    def test_impossible_settings_are_refused(self):
        cases = {
            'production_ns': {'production_ns': 0.0},
            'equilibration_ns': {'equilibration_ns': -1.0},
            'platform': {'platform': 'CUDA2'},
            'precision': {'precision': 'quadruple'},
            'top_n': {'top_n': 0},
            'discard': {'production_ns': 1.0, 'dccm_discard_ns': 1.0},
            'frames': {'production_ns': 0.001, 'frame_interval_ps': 20.0},
        }
        for name, overrides in cases.items():
            with self.subTest(name):
                with self.assertRaises(ValueError):
                    MDConfig(**overrides)

    def test_the_signature_tracks_physics_not_bookkeeping(self):
        base = MDConfig()
        self.assertEqual(base.signature(),
                         MDConfig(top_n='all', deadline_hours=5.0,
                                  dccm_discard_ns=3.0).signature())
        for overrides in ({'temperature_k': 310.0}, {'timestep_fs': 2.0},
                          {'padding_nm': 1.2}, {'seed': 1},
                          {'production_ns': 50.0},
                          {'frame_interval_ps': 10.0}):
            with self.subTest(**overrides):
                self.assertNotEqual(base.signature(),
                                    MDConfig(**overrides).signature())


if __name__ == '__main__':
    unittest.main()
