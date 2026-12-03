import unittest
import numpy as np

from pilotsio.bin_transport import iter_cut_transfers


def frames(series):
    for tick, left in enumerate(series):
        yield {"tick": tick, "history_id": "A", "counts": {"ion": [left, 4-left, 1]}}


def scan(stream, **kwargs):
    plan = dict(history_id="A", tick_unit="fs", retained_ticks=[0,2,4], cuts=[1,2])
    return list(iter_cut_transfers(stream, **(plan | kwargs)))


class BinnedTransportTest(unittest.TestCase):
    def test_backtracking_and_two_cuts(self):
        records = scan(frames([0,3,1,0,0]))
        self.assertEqual(records[0]['observed_entry_lower_bound'], [[2,0]])
        self.assertEqual(records[0]['observed_exit_lower_bound'], [[3,0]])
        self.assertEqual(records[0]['net_change'], [[-1,0]])
        self.assertEqual(records[1]['net_change'], [[1,0]])
        self.assertEqual(records[1]['fine_intervals'], 2)

    def test_big_integer_unit_motion(self):
        huge = 2**63 + 1
        obs = [{'history_id':'A','tick':i, 'counts':{'ion': np.array([huge-i, huge+i], dtype=np.uint64)}}
               for i in [0,1]]
        result, = scan(obs, retained_ticks=[0,1], cuts=[1])
        self.assertEqual(result['net_change'], [[1]])

    def test_refuse_changed_population_or_missing_registered_tick(self):
        items = list(frames([0,1,2,3,4]))
        with self.assertRaisesRegex(ValueError, "missing retained"):
            scan(items[:2]+items[3:])
        with self.assertRaisesRegex(ValueError, "last retained"):
            scan(items[:-1])
        items[1]['counts']['ion'][0] = 3
        with self.assertRaisesRegex(ValueError, "population"):
            scan(items)
        items[1]['history_id'] = 'B'
        with self.assertRaisesRegex(ValueError, "history"):
            scan(items)

    def test_channel_grid_and_types(self):
        items = list(frames([0,1,2]))
        items[1]['counts']['ion'] = [1.1,3.,1.]
        with self.assertRaisesRegex(ValueError, "integer"):
            scan(items,retained_ticks=[0,2])
        items = list(frames([0,1,2]))
        items[0]['counts']['second']=[0,1,1,1]
        with self.assertRaisesRegex(ValueError, "same bins"):
            scan(items,retained_ticks=[0,2])
