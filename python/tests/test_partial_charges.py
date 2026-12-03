import unittest

import numpy as np

from pilotsio.partial_charges import (bin_periodic_site_charges, charge_to_coulomb_m3,
                                      split_periodic_charge)


class PartialChargesTest(unittest.TestCase):

    def test_atom_boundaries_periodic_translation_and_empty_family(self):
        args = dict(period_edges=[0, 8], center=2, radial_edges=[0, 1, 4])
        positions = np.array([2, 3, 1, -2, 6, 10.5, 9.5])
        q = np.array([1, 2, 4, 8, 16, -32, -64])
        expected = np.array([[-64, 28], [-31, 2]])
        np.testing.assert_array_equal(bin_periodic_site_charges(positions, q, **args), expected)
        translated = dict(args, center=18)
        np.testing.assert_array_equal(bin_periodic_site_charges(positions[::-1] - 24, q[::-1],
                                                                 **translated), expected)
        np.testing.assert_array_equal(bin_periodic_site_charges([], [], **args),
                                      np.zeros((2, 2)))

    def test_signed_charge_aggregation_and_areal_conservation(self):
        args = dict(period_edges=[0, 8], center=0, radial_edges=[0, 1, 4])
        q = [1e16, 1, -1e16]
        np.testing.assert_array_equal(bin_periodic_site_charges([0, 0, 0], q, **args).positive,
                                      [1, 0])
        charge = np.array([[1., -3., 7.], [-6., 8., -4.]])
        result = split_periodic_charge(charge, cell_edges=[-1., 0., 2., 3.],
                                       center=0., radial_edges=[0., 1., 2.])
        np.testing.assert_allclose(result.negative, [[1, 7], [-6, -4]])
        np.testing.assert_allclose(result.positive, [[-1.5, -1.5], [4, 4]])
        target = [0., 2., 9.]
        area = 36.
        density = charge_to_coulomb_m3(result.positive, area_nm2=area, device_edges_nm=target)
        areal = (density * np.diff(target) * 1.e-9).sum(axis=-1)
        np.testing.assert_allclose(areal, result.positive.sum(axis=-1)*1.602176634e-19/(area*1e-18))
        projected = split_periodic_charge(np.r_[q, [0., 0., 0.]], cell_edges=np.arange(7),
                                          center=0., radial_edges=[0., 3.])
        np.testing.assert_array_equal(projected.positive, [1])

    def test_reject_mismatched_measure_and_invalid_coordinates(self):
        args = dict(period_edges=[0, 2], center=1, radial_edges=[0, 1])
        for x, q in [([0], [0, 1]), ([0], [np.nan]), ([np.inf], [-1]), ([[1]], [[1]])]:
            with self.assertRaises(ValueError):
                bin_periodic_site_charges(x, q, **args)
        with self.assertRaises(ValueError):
            bin_periodic_site_charges([0], [-1], **dict(args, radial_edges=[0, .5]))
        for area, edges in [(-1, [0, 1, 2]), (1, [0, 2]), (1, [0, 0, 1])]:
            with self.assertRaises(ValueError):
                charge_to_coulomb_m3([-1, 2], area_nm2=area, device_edges_nm=edges)
