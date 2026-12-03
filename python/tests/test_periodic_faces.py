import unittest

import numpy as np

from pilotsio.periodic_faces import counts_to_mol_m3, split_periodic_counts


class PeriodicFaceTest(unittest.TestCase):
    def test_center_on_edge_and_irregular_source(self):
        counts = [[2, 6, 4], [0, 0, 0]]
        a, b = split_periodic_counts(counts, cell_edges=[-1, 0, 2, 3],
                                     center=0, radial_edges=[0, 1, 2])
        np.testing.assert_allclose(a, [[2, 4], [0, 0]])
        np.testing.assert_allclose(b, [[3, 3], [0, 0]])

    def test_wrapped_center_and_unequal_output_cells(self):
        for center in [-3.75, .25, 4.25]:
            neg, pos = split_periodic_counts([1, 2, 3, 4], cell_edges=range(5),
                                             center=center, radial_edges=[0, .5, 2])
            np.testing.assert_allclose(neg, [1.25, 5.25])
            np.testing.assert_allclose(pos, [.5, 3.])
        np.testing.assert_allclose(neg.sum() + pos.sum(), 10.)

    def test_reflection_and_no_cumulative_cancellation(self):
        edges = np.array([0., 1., 1.75, 3., 4.])
        counts = np.array([1.e18, 2., 3., 4.])
        # At the center the increasing side begins with a lightly occupied cell.
        a = split_periodic_counts(counts, cell_edges=edges, center=1, radial_edges=[0, .75, 2])
        self.assertEqual(a.positive[0], 2.)
        b = split_periodic_counts(counts[::-1], cell_edges=-edges[::-1], center=-1,
                                  radial_edges=[0, .75, 2])
        np.testing.assert_allclose(a.negative, b.positive)
        np.testing.assert_allclose(a.positive, b.negative)

    def test_physical_volume_and_rejection(self):
        observed = counts_to_mol_m3([1., 2.], area_nm2=5., device_edges_nm=[-2., 0., 4.])
        np.testing.assert_allclose(observed, 1.e26 / 6.02214076e23)
        for counts, edges, center, radial in [([1], [0, 0], 0, [0, 1]),
                ([1], [0, 2], 0, [0, .9]), ([-1], [0, 2], 0, [0, 1]),
                ([1], [0, 2], float("nan"), [0, 1]), ([1], [0, 1, 2], 0, [0, 1])]:
            with self.assertRaises(ValueError):
                split_periodic_counts(counts, cell_edges=edges, center=center, radial_edges=radial)
        with self.assertRaises(ValueError):
            counts_to_mol_m3([1], area_nm2=0, device_edges_nm=[0, 1])
