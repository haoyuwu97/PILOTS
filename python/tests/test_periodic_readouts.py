import unittest

import numpy as np

from pilotsio.periodic_readouts import periodic_linear_readouts
from pilotsio.periodic_transfer import periodic_cell_averages


class PeriodicReadoutTest(unittest.TestCase):
    def test_joint_triangular_response(self):
        # A unit aperture sees the triangle 2s, 0<s<1 and 2(2-s), 1<s<2.
        orbit = periodic_linear_readouts([[0, 2], [3, 1]], source_edges=[0, 1, 2],
                                         target_edges=[0, 1], weights=np.eye(2)[:, :, None])
        np.testing.assert_array_equal(orbit.values, [[0, 3], [2, 1], [0, 3]])
        np.testing.assert_allclose(orbit.mean, [1, 2])
        np.testing.assert_allclose(orbit.covariance, [[1/3, -1/3], [-1/3, 1/3]])
        self.assertAlmostEqual(orbit.fraction_in_bounds([.5, 1.25], [1.5, 2]), .25)
        self.assertEqual(orbit.fraction_in_bounds([0, 1], [0, 1]), 0)
        self.assertAlmostEqual(orbit.fraction_in_bounds(-np.inf, np.inf), 1)

    def test_full_periods_and_flat_bounds(self):
        orbit = periodic_linear_readouts([[1, 7]], source_edges=[1, 3, 4], target_edges=[-9, 0],
                                         weights=[[[2]], [[0]]])
        # The complete-period average is 2 * (2/3 + 7/3). Fused and
        # unfused sums of the rounded cell weights can differ by one ulp.
        np.testing.assert_allclose(orbit.mean[0], 6., rtol=0., atol=np.spacing(6.))
        self.assertEqual(orbit.mean[1], 0.)
        np.testing.assert_array_equal(orbit.covariance, np.zeros((2, 2)))
        # Inclusive bounds apply to the actual, constant floating-point readout.
        plateau = orbit.values[0]
        np.testing.assert_array_equal(orbit.values, np.broadcast_to(plateau, orbit.values.shape))
        self.assertEqual(orbit.fraction_in_bounds(plateau, plateau), 1)
        self.assertEqual(orbit.fraction_in_bounds([plateau[0], 1], [plateau[0], 2]), 0)

    def test_irregular_grid_direct_averages_and_moments(self):
        src = [2., 2.75, 3., 4.]; target = [-.25, .4, 1., 2.75]
        fields = [[3., -2., 1.], [4., .5, .125]]
        w = np.array([[[1., 0., -.5], [.1, .2, .3]], [[0., 0., 0.], [0., 1., 0.]]])
        orbit = periodic_linear_readouts(fields, source_edges=src, target_edges=target, weights=w)
        for s in (0.05, .57, 1.05, 1.73):
            exact = w.reshape(2, -1) @ periodic_cell_averages(fields, source_edges=src,
                     target_edges=target, phase=s).ravel()
            got = [np.interp(s, orbit.phase_edges, row) for row in orbit.values.T]
            np.testing.assert_allclose(got, exact, atol=1e-13)
        # Two-point Gaussian quadrature integrates products of affine readouts.
        locations = (.5+np.array([-1., 1.])/(2*np.sqrt(3.)))
        q = []; weights = []
        for l, r in zip(orbit.phase_edges[:-1], orbit.phase_edges[1:]):
            for t in locations:
                a = periodic_cell_averages(fields, source_edges=src, target_edges=target, phase=l+(r-l)*t)
                q.append(np.einsum('rfx,fx->r', w, a)); weights.append((r-l)/4)
        m = np.average(q, axis=0, weights=weights)
        np.testing.assert_allclose(orbit.mean, m, atol=1e-13)
        np.testing.assert_allclose(orbit.covariance, ((q-m).T*weights)@(q-m), atol=1e-13)

    def test_invalid_shapes_and_bounds(self):
        with self.assertRaises(ValueError):
            periodic_linear_readouts([[1., 2.]], source_edges=[0., 1., 1.],
                                     target_edges=[0., 1.], weights=[[[1.]]])
        with self.assertRaises(ValueError):
            periodic_linear_readouts([[1., 2.]], source_edges=[0., 1., 2.],
                                     target_edges=[0., 1.], weights=[[[1., 1.]]])
        orbit = periodic_linear_readouts([[1., 2.]], source_edges=[0., 1., 2.],
                                        target_edges=[0., 1.], weights=[[[1.]]])
        for low, high in [(3., 2.), ([1., 2.], 3.), (np.nan, 2.)]:
            with self.assertRaises(ValueError):
                orbit.fraction_in_bounds(low, high)

if __name__ == '__main__':
    unittest.main()
