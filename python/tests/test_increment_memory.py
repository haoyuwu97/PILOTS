import unittest

import numpy as np

from pilotsio.increment_memory import increment_covariance, match_increment_windows


class IncrementMemoryTest(unittest.TestCase):
    def measure(self, ticks, counts, windows):
        return increment_covariance(ticks, counts, windows=windows, history_id="liquid", tick_unit="ps")

    def test_actual_time_matching(self):
        t = [3, 12, 23, 31, 42, 54, 61, 74]
        w = match_increment_windows(t, duration=10, gap=10, tolerance=2)
        self.assertEqual(w, [(0, 1, 2, 3), (1, 2, 3, 4), (2, 3, 4, 5)])
        self.assertEqual(match_increment_windows(t, duration=10, gap=3, tolerance=1), [])
        self.assertEqual(match_increment_windows(t, duration=10, gap=0, tolerance=2)[0], (0, 1, 1, 2))

    def test_ordered_cross_channels_large_unsigned_common_offset(self):
        n = (1 << 64) - 12
        y = np.array([0, 1, 3, 2, 6], dtype=np.uint64) + np.uint64(n)
        q = [(0, 1, 1, 2), (1, 2, 2, 3), (2, 3, 3, 4)]
        s = self.measure(range(5), {"left": y, "right": [2, 4, 4, 6, 7]}, q)
        # Earlier changes [1,2,-1] and [2,0,2], later [2,-1,4] and [0,2,1].
        expected = [[-22/9, 1/3], [16/9, -2/3]]
        np.testing.assert_allclose(s["cross_covariance"], expected)
        self.assertEqual(s["tick_windows"][-1], [2, 3, 3, 4])
        self.assertEqual(s["origins"], 3)

    def test_nearly_identical_large_changes(self):
        n = 1 << 60
        values = [0, n, 0, n, 0, n+1, 0, n+1]
        windows = [(0, 1, 2, 3), (4, 5, 6, 7)]
        out = self.measure(range(8), {"sites": values}, windows)
        self.assertEqual(out["cross_covariance"], [[0.25]])

    def test_time_order_and_support(self):
        for w in [[(0, 2, 1, 3), (1, 2, 2, 3)], [(0, 1, 1, 3)]*2, [(0, 1, 1, 2)]]:
            with self.assertRaises(ValueError):
                self.measure(range(4), {"A": [0, 1, 0, 2]}, w)
        with self.assertRaises(ValueError):
            self.measure(range(4), {"A": [0, 1, 0.5, 2]}, [(0, 1, 1, 2), (1, 2, 2, 3)])
