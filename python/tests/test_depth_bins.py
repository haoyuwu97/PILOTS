import unittest

import numpy as np

from pilotsio.depth_bins import DepthObservation, count_window_bounds, observe, reconstruct


class WindowSupport(unittest.TestCase):
    def test_fractional_bins_aligned_bins_and_preserved_channels(self):
        edges = [1., 2., 5., 6.]
        counts = [[0, 3, 2], [5, 1, 7]]
        lower, upper = count_window_bounds(counts, cell_edges_nm=edges, window_nm=[1.5, 5.8])
        np.testing.assert_array_equal(lower, [3, 1])
        np.testing.assert_array_equal(upper, [5, 13])
        self.assertEqual(count_window_bounds(counts[0], cell_edges_nm=edges, window_nm=[3, 4]), (0, 3))
        self.assertEqual(count_window_bounds(counts[0], cell_edges_nm=edges, window_nm=[2, 5]), (3, 3))

    def test_complement_and_large_counts(self):
        counts = np.array([2**63, 2**63], dtype=np.uint64)
        left = count_window_bounds(counts, cell_edges_nm=[0, 2, 4], window_nm=[0, 3])
        right = count_window_bounds(counts, cell_edges_nm=[0, 2, 4], window_nm=[3, 4])
        self.assertEqual(left, (2**63, 2**64))
        self.assertEqual(left.minimum + right.maximum, 2**64)
        self.assertEqual(left.maximum + right.minimum, 2**64)

    def test_reject_unsupported_windows_and_histograms(self):
        for window in ([0, 0], [-1, 2], [0, 3], [0, 1, 2], [0, np.nan]):
            with self.assertRaises(ValueError):
                count_window_bounds([2, 3], cell_edges_nm=[0, 1, 2], window_nm=window)
        for counts in ([-1, 3], [2.5, 3.5], [True, False], [2], 2):
            with self.assertRaises(ValueError):
                count_window_bounds(counts, cell_edges_nm=[0, 1, 2], window_nm=[0, 1])


class GroupedDepthLabels(unittest.TestCase):
    def test_translation_and_width_weighting(self):
        e = [23, 24, 26, 31, 32, 34]
        o = observe([7]*5, cell_edges_nm=e, cut_indices=[0,3,5], with_centroid=True)
        np.testing.assert_allclose(o.areal_mol_m2,[56.e-9,21.e-9])
        np.testing.assert_allclose(o.centroid_nm,[4.,1.5])
        np.testing.assert_allclose(reconstruct(o), [7]*5)
        for c in ([0,0,0,9,0], [0,0,3,0,8], [3,7,2,1,9]):
            s = observe(c, cell_edges_nm=e, cut_indices=[0,3,5], with_centroid=True)
            t = observe(reconstruct(s), cell_edges_nm=e, cut_indices=[0,3,5], with_centroid=True)
            np.testing.assert_allclose(t.areal_mol_m2,s.areal_mol_m2)
            for x,y in zip(t.centroid_nm,s.centroid_nm):
                if x is None: self.assertIsNone(y)
                else: self.assertAlmostEqual(x,y,places=12)

    def test_groups_and_limiting_cases(self):
        o = observe([0,8,4],cell_edges_nm=[1,3,5,7],cut_indices=[0,2,3])
        np.testing.assert_allclose(reconstruct(o),[4,4,4])
        for bad in ([0,True,3],[0,0,3],[1,3],[0,4],[0,1.5,3]):
            with self.assertRaises(ValueError): observe([1]*3,cell_edges_nm=range(4),cut_indices=bad)
        for c,v in [(-1,None),(1,None),(0,0),(1,.01),(1,float('nan'))]:
            with self.assertRaises(ValueError):
                reconstruct(DepthObservation((0,1,3),(0,2),(c,),(v,)))
