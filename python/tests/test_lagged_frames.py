import itertools
import unittest

from pilotsio.sampling import match_lagged_frames


class LaggedFrameTests(unittest.TestCase):
    def test_nearest_admissible_later_observation(self):
        for times in itertools.combinations(range(8), 5):
            for lag in range(1, 10):
                for tolerance in range(4):
                    expected = []
                    for i, t in enumerate(times):
                        eligible = [(abs(u - t - lag), u, j) for j, u in enumerate(times)
                                    if j > i and abs(u - t - lag) <= tolerance]
                        if eligible:
                            _, endpoint, j = min(eligible)
                            expected.append((i, j, endpoint - t))
                    actual = match_lagged_frames(times, ["a"] * len(times), lag=lag, tolerance=tolerance)
                    self.assertEqual(actual, expected)

    def test_interleaved_histories_and_early_tie(self):
        ticks = [0, 0, 4, 5, 6, 10, 11]
        ids = ["a", "b", "a", "b", "a", "b", "a"]
        pairs = match_lagged_frames(ticks, ids, lag=5, tolerance=1)
        self.assertEqual(pairs, [(0, 2, 4), (1, 3, 5), (3, 5, 5), (4, 6, 5)])

    def test_integer_precision_and_empty_support(self):
        first = 2**64
        got = match_lagged_frames([first, first + 7, first + 11], ["r"] * 3, lag=9, tolerance=2)
        self.assertEqual(got, [(0, 1, 7)])
        self.assertEqual(match_lagged_frames([], [], lag=3, tolerance=0), [])
        self.assertEqual(match_lagged_frames([0, 5], ["a", "b"], lag=5, tolerance=0), [])

    def test_invalid_clock_or_history(self):
        for times, ids in [([0, 0], ["a", "a"]), ([4, 1], ["a", "a"]),
                           ([1], []), ([1.5], ["a"]), ([True], ["a"]),
                           ([0], [""]), ([0], [" a"]), ([0], [None])]:
            with self.assertRaises(ValueError):
                match_lagged_frames(times, ids, lag=3, tolerance=0)
        for lag, tolerance in [(0, 0), (-1, 0), (1, -1), (2, 0.5)]:
            with self.assertRaises(ValueError):
                match_lagged_frames([0], ["a"], lag=lag, tolerance=tolerance)


if __name__ == "__main__":
    unittest.main()
