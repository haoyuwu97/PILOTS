import unittest

import numpy as np
from numpy.testing import assert_allclose
from device import stock
from stationary import solve


class IndependentInventories(unittest.TestCase):
    def test_legacy_and_explicit_equal_agree(self):
        legacy = solve(10, 2., -30, 80, stock_multiplier=1.7)
        explicit = solve(10, 2., -30, 80, species_mean_mol_m3=[1.7*stock]*2)
        assert_allclose(legacy[1], explicit[1], rtol=2e-13, atol=1e-12)

    def test_signed_and_zero_inventories_are_stationary(self):
        for target in ([17., 4.], [0., 8.], [4., 0.], [0., 0.]):
            d, state, obs, fields = solve(10, 2., -30, 80, species_mean_mol_m3=target)
            with self.subTest(target=target):
                assert_allclose([fields['Na'].mean(), fields['Cl'].mean()], target, atol=1.e-10)
                self.assertLess(obs['max_ionic_flux_mol_m2_s'], 1.e-10)
                assert_allclose(d.integrate(state, [20.], 80, 1.e-8)[0][:d.L-2],
                                state[:d.L-2], atol=1.e-10, rtol=3.e-12)
                self.assertEqual(obs['na_mu_over_kT'] is None, target[0]==0)
                self.assertEqual(obs['cl_mu_over_kT'] is None, target[1]==0)

    def test_strong_cation_excess_at_positive_gate(self):
        device, state, obs, fields = solve(24, 2.5, -30, 80, species_mean_mol_m3=[57., 27.])
        self.assertGreater(fields['p'].min(), 0.)
        self.assertLess(obs['max_residual'], 2.e-12)
        face = fields['jex'][:, -1].sum() * device.dz * 1.e-3
        assert_allclose(face, -obs['IS_uA_m'], atol=1.e-7)

    def test_invalid_inventory_fails_before_solving(self):
        for invalid in ([None, 1.], [1.], [np.nan, 1.], [-1., 4.], [True, False]):
            with self.assertRaises(ValueError):
                solve(10, 2., -30, 80, species_mean_mol_m3=invalid)
        with self.assertRaises(ValueError):
            solve(10, 2., -30, 80, stock_multiplier=2., species_mean_mol_m3=[1., 1.])
