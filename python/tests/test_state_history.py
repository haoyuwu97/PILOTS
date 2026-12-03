import unittest

from pilotsio.state_history import SequenceCount, StateFrame, iter_state_triples


def sample(tick, ids=(3, 8, 5), states=("bath", "bath", "bound"), history="sample"):
    return StateFrame(history, tick, ids, states)


class StateHistoryTests(unittest.TestCase):
    def test_irregular_observed_triples_align_ids(self):
        start = sample(0)
        middle = sample(2, (8, 5, 3), ("film", "bound", "film"))
        end = sample(11, (5, 3, 8), ("bound", "bath", "bath"))
        later = sample(12, states=("film", "film", "bath"))
        first, second = iter_state_triples(iter([start, middle, end, later]), tick_unit="ps")
        self.assertEqual(first.counts, (SequenceCount("bath", "film", "bath", 2),
                                        SequenceCount("bound", "bound", "bound", 1)))
        self.assertEqual(first.cohort_size, 3)
        self.assertEqual((first.tick_unit, first.ticks, first.gaps), ("ps", (0, 2, 11), (2, 9)))
        self.assertEqual((second.history_id, second.gaps), ("sample", (9, 1)))
        self.assertEqual(second.counts, (SequenceCount("bound", "bound", "bath", 1),
                                         SequenceCount("film", "bath", "film", 2)))
        self.assertEqual(list(iter_state_triples([start, middle], tick_unit="fs")), [])

    def test_incomplete_or_incompatible_observations(self):
        invalid = [sample(1, ids=(3, 3, 5)), sample(1, ids=(3, 7, 5)), sample(1, ids=(3,)),
                   sample(1, history="other"), sample(0), sample(0.5), sample(1, ids=(3, True, 5)),
                   sample(1, states=("film", "", "bath")), sample(1, states="abc")]
        for frame in invalid:
            with self.subTest(frame=frame), self.assertRaises(ValueError):
                list(iter_state_triples([sample(0), frame], tick_unit="ps"))
        with self.assertRaises(ValueError):
            list(iter_state_triples([], tick_unit=""))

    def test_reused_mutable_arrays_are_snapshotted(self):
        states = ["outside"]
        def stream():
            for time, label in [(0, "outside"), (1, "inside"), (2, "outside")]:
                states[0] = label
                yield sample(time, ids=(4,), states=states)
        result, = iter_state_triples(stream(), tick_unit="s")
        self.assertEqual(result.counts, (SequenceCount("outside", "inside", "outside", 1),))


if __name__ == "__main__":
    unittest.main()
