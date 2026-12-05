"""Compare installed bounds to complete ID assignments on tiny records."""
from itertools import product, permutations
import unittest

from pilotsio.passage_bounds import iter_gross_passage_bounds


def oracle(observations, total):
    states = {(tuple([-1]*total), 0)}
    for first, second in observations:
        layouts = set(permutations([0]*first + [1]*second + [-1]*(total-first-second)))
        states = {(tuple(x if x >= 0 else old for x, old in zip(layout, memory)),
                   score + sum(old >= 0 and x >= 0 and x != old for x, old in zip(layout, memory)))
                  for memory, score in states for layout in layouts}
    costs = [score for memory, score in states]
    return min(costs), max(costs)


class TestGrossPassages(unittest.TestCase):
    def test_all_three_frame_histories(self):
        for total in range(1, 4):
            stocks = [(a,b) for a in range(total+1) for b in range(total+1-a)]
            for counts in product(stocks, repeat=3):
                frames = [(t,a,b) for t,(a,b) in enumerate(counts)]
                record = list(iter_gross_passage_bounds(frames,total=total))[-1]
                self.assertEqual(record[-2:], oracle(counts,total))

    def test_return_unknown_and_gap(self):
        counts = [(0,1),(1,0),(0,0),(0,1),(0,1),(1,0)]
        times = [0,1,2,3,7,8]
        observed = list(iter_gross_passage_bounds(
            [(t,a,b) for t,(a,b) in zip(times,counts)], total=2,max_gap=2))
        lo,hi = oracle(counts[:4],2)
        lo2,hi2 = oracle(counts[4:],2)
        self.assertEqual(observed[-1][-2:], (lo+lo2,hi+hi2))
        self.assertEqual(observed[-1].segment, 2)

    def test_invalid_observation(self):
        for frames in [[(0,3,1)],[(0,1,0),(0,0,2)],[(0,0.5,1)]]:
            with self.assertRaises(ValueError):
                list(iter_gross_passage_bounds(frames,total=2))


if __name__ == '__main__':
    unittest.main()
