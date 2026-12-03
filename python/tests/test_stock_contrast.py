import unittest

import numpy as np
from pilotsio.stock_contrast import summarize_stock_changes


class StockContrastTest(unittest.TestCase):
    def setUp(self):
        # Moving one site from A to B keeps their combined stock unchanged.
        self.spec = dict(ticks=[0, 5, 17], history_id="fluid", tick_unit="ps",
                         counts={"A": [[0, 1, 0], [0, 0, 0], [0, 1, 0]],
                                 "B": [[0, 0, 0], [0, 1, 0], [0, 0, 0]]},
                         regions=[[0, 2], [1, 3]], pairs=[[0, 1], [1, 2]],
                         weights={"A": 1., "B": 1.}, signal_unit="sites")

    def test_overlaps_and_anticorrelation(self):
        out = summarize_stock_changes(**self.spec)
        self.assertEqual(out["changes"], [[-1, 1], [1, -1]])
        self.assertEqual(out["tick_pairs"], [(0, 5), (5, 17)])
        self.assertEqual(out["selected_bins"], [0, 1, 2])
        self.assertEqual(out["distinct_observation_count"], 3)
        self.assertEqual(out["count_covariance"], [[1, -1], [-1, 1]])
        self.assertEqual(out["signal_variance"], 0.)
        out = summarize_stock_changes(**{**self.spec, "weights": {"A": 1., "B": -2.}})
        self.assertEqual(out["signal_changes"], [-3., 3.])
        self.assertEqual(out["signal_variance"], 9.)

    def test_large_integer_stocks(self):
        counts = np.array([[2**63, 2**63], [2**63, 2**63 + 1]], dtype=np.uint64)
        out = summarize_stock_changes([0, 2], {"A": counts}, regions=[[0, 2]],
                                      pairs=[(0, 1)], weights={"A": 1}, history_id="x",
                                      tick_unit="s", signal_unit="sites")
        self.assertEqual(out["changes"], [[1]])
        self.assertEqual(out["signal_variance"], 0.)

    def test_invalid_pair_support_and_schema(self):
        for update in ({"weights": {"A": 1}}, {"ticks": [1, 4, 4]},
                       {"pairs": [(0, 1), (0, 1)]}, {"pairs": [(0, 3)]},
                       {"regions": [[0, 4]]}, {"regions": []},
                       {"counts": {"A": [[0.1]] * 3, "B": [[0]] * 3}},
                       {"weights": {"A": True, "B": 1}}, {"pairs": []},
                       {"tick_unit": ""}):
            with self.subTest(update=update), self.assertRaises(ValueError):
                summarize_stock_changes(**{**self.spec, **update})


if __name__ == "__main__":
    unittest.main()
