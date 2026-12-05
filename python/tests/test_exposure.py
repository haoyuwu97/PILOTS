import unittest

import numpy as np

from pilotsio.exposure import average_exposures


class ExposureTests(unittest.TestCase):
    def test_irregular_clipped_common_grid(self):
        t = np.array([0., 1., 3.5, 5., 8.])
        y = np.column_stack((4 * t - 3, 7 - t))
        windows = np.array([[1.25, 7.5], [0., 1.], [4., 4.25]])
        result = average_exposures(t, y, windows)
        mid = windows.mean(axis=1)
        expected = np.column_stack((4 * mid - 3, 7 - mid))
        np.testing.assert_allclose(result.mean, expected)
        np.testing.assert_allclose(result.integral, expected * np.diff(windows, axis=1))
        np.testing.assert_array_equal(result.intervals, [3, 1, 1])
        np.testing.assert_array_equal(result.largest_spacing, [3, 1, 1.5])

    def test_segment_jump_and_observation_gap(self):
        t = [0, 1, 1, 4]
        y = [2, 2, 8, 8]
        segments = ["pre", "pre", "post", "post"]
        result = average_exposures(t, y, [[0, 1], [1, 4], [0, 4]], segments=segments)
        np.testing.assert_array_equal(result.mean, [2, 8, 6.5])
        np.testing.assert_array_equal(result.intervals, [1, 1, 2])
        with self.assertRaisesRegex(ValueError, "segment boundary"):
            average_exposures([0, 1, 2, 4], y, [[0, 4]], segments=segments)
        with self.assertRaisesRegex(ValueError, "strictly increase"):
            average_exposures(t, y, [[0, 4]])
        with self.assertRaisesRegex(ValueError, "max_gap"):
            average_exposures([0, 50], [2, 8], [[1, 2]], max_gap=5)

    def test_outside_and_invalid_inputs(self):
        for w in ([[-1, 1]], [[2, 4]], [[1, 1]], [[2, 1]], [[np.nan, 2]]):
            with self.assertRaises(ValueError):
                average_exposures([0, 1, 3], [1, 1, 1], w)
        with self.assertRaises(ValueError):
            average_exposures([0, 1], [0, np.inf], [[0, 1]])
        with self.assertRaises(ValueError):
            average_exposures([0, 1], [0, 1], [[0, 1]], segments=["one"])
        with self.assertRaises(ValueError):
            average_exposures([2, 1], [0, 1], [[1, 2]])
