import unittest

from pilotsio.occupancy_runs import iter_occupancy_runs


def runs(ticks, counts, **kw):
    return list(iter_occupancy_runs((("a", t, v) for t, v in zip(ticks, counts)),
                                   tick_unit="step", **kw))


class TestOccupancyRuns(unittest.TestCase):
    def test_observation_brackets_and_peak(self):
        r = runs([0, 3, 4, 6, 10, 11], [1, 2, 4, 1, 2, 0], threshold=2)
        self.assertEqual([(q.first_tick, q.last_tick, q.samples, q.peak_count,
                           q.previous_below_tick, q.next_below_tick) for q in r],
                         [(3, 4, 2, 4, 0, 6), (10, 10, 1, 2, 6, 11)])
        self.assertTrue(all((q.left_boundary, q.right_boundary) == ("observed", "observed")
                            for q in r))

    def test_gaps_do_not_connect_histories_on_either_side(self):
        r = runs([0, 2, 9, 11, 17, 19], [1, 0, 1, 3, 1, 1], max_gap=2)
        self.assertEqual([(q.segment, q.left_boundary, q.right_boundary) for q in r],
                         [(0, "history_start", "observed"), (1, "gap", "gap"),
                          (2, "gap", "history_end")])
        self.assertIsNone(r[1].previous_below_tick)
        self.assertIsNone(r[1].next_below_tick)
        self.assertEqual(r[-1].samples, 2)

    def test_stream_end_and_empty(self):
        self.assertEqual(runs([], []), [])
        self.assertEqual(runs([0, 1], [0, 0]), [])
        r, = runs([0], [1])
        self.assertEqual((r.first_tick, r.last_tick, r.samples), (0, 0, 1))
        self.assertEqual((r.left_boundary, r.right_boundary), ("history_start", "history_end"))

    def test_reject_malformed_support(self):
        for ticks, counts, options in [([0, 0], [1, 1], {}), ([1, 0], [1, 0], {}),
                                       ([0], [-1], {}), ([0], [1.2], {}), ([0], [True], {}),
                                       ([0], [1], {"threshold": 0}), ([0], [1], {"max_gap": 0})]:
            with self.subTest(ticks=ticks, counts=counts, options=options), self.assertRaises(ValueError):
                runs(ticks, counts, **options)
        with self.assertRaises(ValueError):
            list(iter_occupancy_runs([("a", 1, 1), ("b", 2, 0)], tick_unit="steps"))
