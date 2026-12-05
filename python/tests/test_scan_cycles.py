import unittest

import numpy as np

from pilotsio.scan_cycles import integrate_scan_cycle


class ScanCycleTests(unittest.TestCase):
    def test_crossings_unequal_knots_and_multichannel(self):
        # On 0..3, response is 2*x-2 on ascent and zero on descent.
        # The downward path samples a different set of drive knots.
        x = np.array([0, .25, 3, 3, 2, 1.5, 0])
        y = np.array([-2, -1.5, 4, 0, 0, 0, 0])
        t = np.array([0, 1, 3, 3, 4, 6, 9])
        obs = np.stack([y, -y], axis=1)[:, :, None]
        a = integrate_scan_cycle(t, x, obs)
        np.testing.assert_allclose(a.positive_area[:, 0], [4, 1])
        np.testing.assert_allclose(a.negative_area[:, 0], [-1, -4])
        np.testing.assert_allclose(a.signed_area[:, 0], [3, -3])
        # Starting on the descending leg leaves the orientation relative to
        # drive unchanged. The observed closing jump is at fixed drive.
        reverse = integrate_scan_cycle(t, [3, 2, 0, 0, .25, 2, 3], [0, 0, 0, -2, -1.5, 2, 4])
        self.assertAlmostEqual(reverse.signed_area, 3)

    def test_hold_preserves_both_moving_sides(self):
        a = integrate_scan_cycle([0, 1, 3, 4, 5, 6], [0, 1, 1, 2, 2, 0], [1, 1, 3, 3, 0, 0])
        np.testing.assert_allclose(a.opening_left, [1, 3])
        np.testing.assert_allclose(a.opening_right, [1, 3])
        self.assertAlmostEqual(a.signed_area, 4)

    def test_support(self):
        for t, x, obs in [
            ([0, 1, 2], [0, 1, 2], [0, 1, 2]),
            (range(5), [0, 1, 0, 1, 0], range(5)),
            ([0, 0, 1], [0, 1, 0], [0, 1, 2]),
            ([0, 2, 1], [0, 1, 0], [0, 1, 2]),
            (range(3), [0, 1, 0], [0, np.nan, 2]),
            (range(3), [0, 1, 0], [1, 2]),
            (range(3), [0, 1, 0], [1j, 2j, 3j]),
        ]:
            with self.subTest(x=x):
                with self.assertRaises(ValueError):
                    integrate_scan_cycle(t, x, obs)


if __name__ == "__main__":
    unittest.main()
