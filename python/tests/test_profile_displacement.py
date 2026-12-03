import unittest

import numpy as np

from pilotsio.profile_displacement import couple_density_profiles


class ProfileDisplacementTests(unittest.TestCase):
    def test_translation_and_subcell_bound(self):
        p = couple_density_profiles([2, 0, 0], [0, 0, 2], source_edges=[0, 1, 3, 4], target_edges=[0, 1, 3, 4])
        self.assertAlmostEqual(p.mass, 2)
        np.testing.assert_allclose([p.signed_mean, p.wasserstein_1, p.wasserstein_2, p.cell_only_lower_bound_1], [3, 3, 3, 2])
        np.testing.assert_allclose(p.cell_averages(.5, [0, 1.5, 2, 2.5, 4]), [0, 2, 2, 0])

    def test_inward_motion_crosses_and_preserves_centroid(self):
        p = couple_density_profiles([1], [2], source_edges=[-1, 1], target_edges=[-.5, .5])
        np.testing.assert_allclose([p.signed_mean, p.wasserstein_1, p.wasserstein_2], [0, .25, .5 / np.sqrt(3)], atol=1e-15)
        np.testing.assert_allclose(p.cell_averages(.5, [-1, -.75, .75, 1]), [0, 4 / 3, 0])
        self.assertEqual(p.cell_only_lower_bound_1, 0)

    def test_unequal_grids_and_interior_empty_cells(self):
        a=[1, 0, 3]; b=[0, 1.5, 1.5, 1]; ea=[0, 1, 3, 4]; eb=[0, 1, 1.25, 3, 4]
        p = couple_density_profiles(a, b, source_edges=ea, target_edges=eb)
        np.testing.assert_allclose(p.cell_averages(0, ea), a)
        np.testing.assert_allclose(p.cell_averages(1, eb), b)
        self.assertLessEqual(abs(p.signed_mean), p.wasserstein_1)
        self.assertLessEqual(p.wasserstein_1, p.wasserstein_2)
        for t in np.linspace(0, 1, 11):
            d = p.cell_averages(t, ea)
            self.assertTrue((d >= 0).all())
            self.assertAlmostEqual(np.diff(ea) @ d, 4)

    def test_endpoint_roundoff_and_exact_grid_alignment(self):
        p = couple_density_profiles([1], [1], source_edges=[-.1, .3], target_edges=[-.1, .3])
        for t in [0., .25, .95, 1.]:
            np.testing.assert_array_equal(p.cell_averages(t, [-.1, .3]), [1.])

    def test_invalid_stock_and_truncated_grid(self):
        for a,b in [([-1],[1]), ([0],[0]), ([1],[2]), ([True],[1]), ([np.nan],[1])]:
            with self.assertRaises(ValueError):
                couple_density_profiles(a,b, source_edges=[0,1], target_edges=[0,1])
        p=couple_density_profiles([1],[1],source_edges=[0,1],target_edges=[0,1])
        for t,e in [(2,[0,1]), (.5,[.01,1]), (.5,[0,0,1]), (.5,[0,np.inf])]:
            with self.assertRaises(ValueError):
                p.cell_averages(t,e)
