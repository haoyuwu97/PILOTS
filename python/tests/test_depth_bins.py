import unittest

import numpy as np

from pilotsio.depth_bins import DepthObservation, observe, reconstruct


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
