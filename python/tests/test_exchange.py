import itertools
import unittest

import numpy as np

from pilotsio.exchange import endpoint_exchange_bounds


class ExchangeTests(unittest.TestCase):
    def test_all_endpoint_matchings(self):
        for n in range(6):
            by_counts = {}
            masks = list(itertools.product((False, True), repeat=n))
            for start in masks:
                for end in masks:
                    entries = sum(not a and b for a, b in zip(start, end))
                    exits = sum(a and not b for a, b in zip(start, end))
                    by_counts.setdefault((sum(start), sum(end)), set()).add((entries, exits))
            for (before, after), observed in by_counts.items():
                bounds = endpoint_exchange_bounds(before, after, n)
                predicted = {(e, e - bounds.net_in)
                             for e in range(bounds.entries_min, bounds.entries_max + 1)}
                self.assertEqual(predicted, observed)
                self.assertEqual((bounds.exits_min, bounds.exits_max),
                                 (min(x for _, x in observed), max(x for _, x in observed)))
                self.assertEqual({e + x for e, x in observed},
                                 set(range(bounds.changed_min, bounds.changed_max + 1, 2)))

    def test_species_and_time_axes(self):
        got = endpoint_exchange_bounds([[2, 0], [5, 1]], [[2, 1], [2, 5]], [[4, 3], [5, 5]])
        np.testing.assert_array_equal(got.net_in, [[0, 1], [-3, 4]])
        np.testing.assert_array_equal(got.changed_max, [[4, 1], [3, 4]])

    def test_overflow_boundary(self):
        n = np.iinfo(np.int64).max
        self.assertEqual(endpoint_exchange_bounds(n, 0, n).net_in, -n)
        self.assertEqual(endpoint_exchange_bounds(n, n, n).changed_max, 0)
        self.assertEqual(endpoint_exchange_bounds(n//2, n//2 + 1, n).changed_max, n)

    def test_input_contract(self):
        for args in [(1, 2, 1), (-1, 0, 1), (1.2, 2, 3), (True, False, 3),
                     ([1, 2], [[1], [2]], 5), ([1, 2], [2, 1], [4]),
                     (0, 0, np.uint64(2**63)), (0, 0, -1)]:
            with self.subTest(args=args), self.assertRaises(ValueError):
                endpoint_exchange_bounds(*args)
