"""Regression tests for signed fixed material charge in the two-domain reference."""
import unittest

import numpy as np

from device import F, p0
from stationary import BiasDevice, solve


class ImmobileChargeTest(unittest.TestCase):
    def test_defaults_and_zero_map(self):
        a = solve(6, 2.5, -30, 80)
        b = solve(6, 2.5, -30, 80, fixed_charge_mol_m3=np.zeros((6, 6)))
        np.testing.assert_array_equal(a[1], b[1])

    def test_local_poisson_source_and_gauss_law(self):
        n = 6
        source = np.zeros((n, n))
        source[1, :3] = 21.
        source[-1, 4] = -5.
        d0 = BiasDevice(n, 2.5, -30)
        d = BiasDevice(n, 2.5, -30, fixed_charge_mol_m3=source)
        y = np.r_[np.full(2*d.N, 30.), np.full(d.H, p0), 0., 0.]
        q0 = d0.read(y, 0)
        q = d.read(y, 0)
        shift = d.flux(y)[0] - d0.flux(y)[0]
        np.testing.assert_allclose(d.P @ shift, d.scale * source.ravel(), rtol=1.e-12, atol=2.e-12)
        self.assertAlmostEqual((q-q0).sum(), -source.sum()*d.vol*F*1.e-6, places=9)
        self.assertLess(d.read(y, 0, q)['gauss_pCm'], 2.e-9)
        source[:] = 0
        np.testing.assert_array_equal(q, d.read(y, 0))

    def test_transient_at_stationary_solution(self):
        source = np.zeros((8, 8))
        source[:2, :] = -12.
        source[2:4, :] = 16.
        d, y, obs, _ = solve(8, 2.5, -30, 65, species_mean_mol_m3=[40, 60],
                              fixed_charge_mol_m3=source)
        after = d.integrate(y, [10], 65, 1.e-8)[0]
        np.testing.assert_allclose(after[:-2], y[:-2], atol=5.e-10, rtol=0)
        self.assertLess(obs['poisson_V_consistency'], 2.e-12)

    def test_invalid_map(self):
        for invalid in (np.zeros(8), np.full((8, 8), np.nan), np.full((8, 8), True)):
            with self.assertRaises(ValueError):
                BiasDevice(8, 2.5, -30, fixed_charge_mol_m3=invalid)


if __name__ == '__main__':
    unittest.main()
