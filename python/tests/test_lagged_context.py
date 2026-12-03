import random
import unittest

from pilotsio.lagged_context import iter_lagged_contexts, summarize_lagged_contexts


def items(ticks):
    return [("history", t, {"mode": str(i%3), "count": i%2}) for i,t in enumerate(ticks)]


class ContextTest(unittest.TestCase):
    def test_all_origins_against_independent_brute_force(self):
        ticks = sorted(random.Random(37).sample(range(300), 70))
        data = items(ticks)
        for past,future,tolerance,gap in [(2,8,1,None),(5,5,0,8),(13,18,5,10),(4,6,20,7)]:
            got = list(iter_lagged_contexts(iter(data),tick_unit="sample",
                                             past_lag=past,future_lag=future,
                                             tolerance=tolerance,max_gap=gap))
            self.assertEqual([r["tick"] for r in got],ticks)
            permitted = {}
            for i,t in enumerate(ticks):
                permitted[t] = permitted[ticks[i-1]] if i and (not gap or t-ticks[i-1]<=gap) else i
            for i,row in enumerate(got):
                t=ticks[i]
                for name,target,side in [("past",t-past,-1),("future",t+future,1)]:
                    candidates=[v for v in ticks if (v-t)*side>0 and permitted[v]==permitted[t] and abs(v-target)<=tolerance]
                    wanted=min(candidates,key=lambda v:(abs(v-target),v)) if candidates else None
                    self.assertEqual(row[name+"_tick"],wanted)
                    self.assertEqual(row[name],None if wanted is None else data[ticks.index(wanted)][2])

    def test_ties_and_shared_denominator(self):
        data=items([0,2,5,8,10])
        get=dict(past_lag=4,future_lag=4,tolerance=1,tick_unit="fs")
        rows=list(iter_lagged_contexts(data,**get))
        self.assertEqual((rows[2]["past_tick"],rows[2]["future_tick"]),(0,8))
        got=summarize_lagged_contexts(data,**get)
        self.assertEqual(got["matched"],1)
        self.assertEqual(sum(got[k] for k in ["matched","no_past","no_future","no_endpoints"]),5)
        self.assertEqual(got["transitions"][0]["probability_given_state"],1)
        self.assertEqual(got["channels"],["count","mode"])

    def test_empty_changes_and_mutation(self):
        opts=dict(tick_unit="ticks",past_lag=1,future_lag=1)
        self.assertEqual(summarize_lagged_contexts([],**opts)["matched"],0)
        for bad in [[("a",0,{"s":1}),("b",1,{"s":2})],
                    [("a",0,{"s":1}),("a",1,{"v":2})],
                    [("a",0,{"s":True})],items([1,1])]:
            with self.assertRaises(ValueError):
                list(iter_lagged_contexts(bad,**opts))
        stream=iter_lagged_contexts(items(range(6)),**opts)
        first=next(stream);first["future"]["count"]="corrupted"
        second=next(stream);self.assertEqual(second["state"]["count"],1)


if __name__ == "__main__":
    unittest.main()
