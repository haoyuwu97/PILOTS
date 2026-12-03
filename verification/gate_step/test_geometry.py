"""Targeted verification of a movable film boundary and conservative depth mapping."""
import unittest
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from device import Device, p0, stock
from geometry import map_profile
from stationary import solve


class TestLayerGeometry(unittest.TestCase):
    def test_inventory_for_each_layer(self):
        # Treat each original bin as a species to check all overlap weights.
        profile = np.eye(12)
        for n, film in [(12, 1), (24, 7), (36, 25), (48, 47)]:
            with self.subTest(n=n, film=film):
                rows = map_profile(profile, n, film)
                dz = 24 / n
                assert_allclose(dz * rows[:, :film].sum(axis=1), 2 * profile[:, :6].sum(axis=1))
                assert_allclose(dz * rows[:, film:].sum(axis=1), 2 * profile[:, 6:].sum(axis=1))
                self.assertTrue(np.all(rows >= 0))
        assert_array_equal(map_profile(profile, 24, 12), np.repeat(profile, 2, axis=1))

    def test_zero_bias_chemical_partition(self):
        # Equal species offsets give an exact neutral solution at zero bias.
        n, w = 12, 1.25
        for film in (1, 6, 11):
            with self.subTest(film=film):
                d, _, obs, fields = solve(n, w, 0, 0, n_film=film)
                bath = stock * n / (n-film + film*np.exp(-w))
                expected = np.r_[np.full(film, np.exp(-w)*bath), np.full(n-film, bath)]
                for ion in ('Na', 'Cl'):
                    assert_allclose(fields[ion], np.tile(expected[:, None], (1, n)), atol=3e-11)
                assert_allclose(fields['phi'], 0, atol=1e-12)
                assert_allclose(fields['p'], p0, atol=1e-10)
                self.assertLess(abs(obs['ID_uA_m']), 1e-9)
                self.assertEqual(np.bincount(d.ind).tolist(), [film, film, n])

    def test_transient_contacts_interface_and_tangent(self):
        n = 12
        for film in (4, 9):
            with self.subTest(film=film):
                d = Device(n, 1.25, film)
                profile = map_profile(np.full((2, 12), stock), n, film)
                state0 = np.r_[np.repeat(profile.ravel(), n), np.full(d.H, p0), 0., 0.]
                initial_charge = d.read(state0, 0)
                y = d.integrate(state0, [20.], 50., 1e-8)[0]
                r = d.read(y, 50., initial_charge)
                f = d.fields(y, 50.)
                assert_allclose(r['ID'], f['jex'][:, -1].sum() * d.dz * 1e-3)
                assert_allclose(r['IS'], -f['jex'][:, 0].sum() * d.dz * 1e-3)
                for ion in ('Na', 'Cl'):
                    assert_allclose(r['J_' + ion], -f[ion+'_Jz'][film].mean())
                    assert_allclose(f[ion].mean(), stock, atol=2e-11)
                    assert_array_equal(f[ion+'_Jz'][[0, -1], :], 0.)
                    assert_array_equal(f[ion+'_Jx'][:, [0, -1]], 0.)
                self.assertLess(r['kcl_pCm'], 1e-8)
                self.assertLess(r['gauss_pCm'], 1e-8)

                # Compare the analytical tangent along the Poisson constraint
                # with a central directional difference in the mobile fields.
                rng = np.random.default_rng(17)
                direction = rng.normal(size=d.L)
                phi_direction = d.lu.solve(d.Q @ direction)
                expected = (d.flux(y, True) @ np.r_[direction, phi_direction])[:d.L]
                h = 1e-5
                numerical = d.div @ (d.flux(y+h*direction)[1]-d.flux(y-h*direction)[1])/(2*h)
                assert_allclose(expected, numerical, rtol=3e-6, atol=4e-9)


if __name__ == '__main__':
    unittest.main()
