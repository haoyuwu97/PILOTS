import itertools
import unittest

from pilotsio.buffered_passages import iter_buffered_passages


def records(stocks, **kwargs):
    return list(iter_buffered_passages([(i, a, b) for i,(a,b) in enumerate(stocks)], **kwargs))


def possible_costs(frames, n):
    # Independent labeled trajectories: 0=buffer, 1=first, 2=second.
    paths = {(tuple([0]*n),0,0)}
    for a,b in frames:
        occupations = [x for x in itertools.product(range(3), repeat=n) if x.count(1)==a and x.count(2)==b]
        new = set()
        for old, f, s in paths:
            for x in occupations:
                new.add((tuple(k or previous for k,previous in zip(x,old)),
                         f + sum(k==1 and p==2 for k,p in zip(x,old)),
                         s + sum(k==2 and p==1 for k,p in zip(x,old))))
        paths = new
    return {(f,s) for _,f,s in paths}


class TestBufferedPassages(unittest.TestCase):
    def test_entire_record_carries_information(self):
        rec = records([(0,1),(0,0),(1,0),(0,0),(0,1)],total=1)[-1]
        self.assertEqual((rec.to_first,rec.to_second),(1,1))
        rec = records([(0,0),(1,0)],total=1)[-1]
        self.assertEqual((rec.to_first,rec.to_second),(0,0))

    def test_all_labeled_realizations(self):
        states = [(a,b) for a in range(3) for b in range(3-a)]
        for sequence in itertools.product(states,repeat=4):
            feasible = possible_costs(sequence, 2)
            rec = records(sequence,total=2)[-1]
            pair = rec.to_first,rec.to_second
            self.assertEqual(pair, (min(x for x,_ in feasible),min(y for _,y in feasible)))
            self.assertIn(pair,feasible)

    def test_amount_and_unbounded_integer_precision(self):
        r = records([(0,.45),(0,0),(.3,0)],total=.5,counts=False)[-1]
        self.assertAlmostEqual(r.to_first,.25)
        n = 10**35
        self.assertEqual(records([(n-2,2),(n-1,1)],total=n)[-1].to_first,1)

    def test_gap_discards_unsupported_interval(self):
        frames=[(0,0,1),(1,1,0),(7,0,1),(8,1,0)]
        r=list(iter_buffered_passages(frames,total=1,max_gap=1))[-1]
        self.assertEqual((r.segment,r.to_first,r.to_second),(2,2,0))

    def test_invalid_inputs(self):
        for data, kw in [([(0,2,1)],{}), ([(0,0,.5)],{}), ([(0,True,0)],{}),
                         ([(0,0,1),(0,1,0)],{}), ([(float('nan'),0,1)],{}),
                         ([(0,float('nan'),1)],{'counts':False}), ([],{'max_gap':-1})]:
            with self.assertRaises(ValueError):list(iter_buffered_passages(data,total=2,**kw))
