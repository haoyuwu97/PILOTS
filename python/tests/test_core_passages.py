import unittest

from pilotsio.core_passages import iter_core_passages
from pilotsio.plane_crossings import PlaneFrame


def frame(t, fractions, images=None, ids=None, plane=0., plane_image=0):
    ids = list(range(1,len(fractions)+1)) if ids is None else ids
    images = [0]*len(ids) if images is None else images
    return "one", t, PlaneFrame(ids, fractions, images, plane, plane_image)


class CorePassagesTest(unittest.TestCase):
    def observe(self, frames, w=.125, gap=None):
        return list(iter_core_passages(frames, half_width=w, tick_unit="ps", max_gap=gap))

    def test_band_spanning_three_observations_and_return(self):
        seq=[frame(0,[.7,.3]),frame(2,[.3,.95],ids=[2,1]),frame(5,[.05,.3],[1,0]),
             frame(6,[.3,.3],[1,0]),frame(10,[.94,.3]),frame(11,[.7,.3])]
        out=self.observe(seq)
        hits=[r for r in out if r["kind"]=="passage"]
        self.assertEqual([(z["id"],z["last_departure_core_tick"],z["arrival_core_tick"],
                           z["signed_minimum"],z["reverses_previous"]) for z in hits],
                         [(1,0,6,1,False),(1,6,11,-1,True)])
        self.assertEqual([r["minimum_traversals"] for r in out if r["kind"]=="segment"],[2,0])

    def test_gap_and_unobserved_core(self):
        seq=[frame(0,[.7,.95]),frame(12,[.3,.99],[1,0]),frame(13,[.7,.05])]
        out=self.observe(seq,gap=3)
        hits=[r for r in out if r["kind"]=="passage"]
        self.assertEqual([(r["segment"],r["arrival_number"],r["reverses_previous"]) for r in hits],[(1,1,False)])
        summary=[r for r in out if r["kind"]=="segment" and r["id"]==2]
        self.assertEqual([(r["ended_by"],r["first_core_tick"]) for r in summary],[("gap",None),("end",None)])

    def test_moving_plane_periods_and_exact_edges(self):
        large=1<<60
        # At exactly +width the right core includes the point; at -width
        # the left core excludes it. Retain these half-open edge conventions.
        seq=[frame(0,[.875],[large]),frame(1,[.125],[large+1]),
             frame(3,[.125],[large+1],plane=0.,plane_image=2)]
        out=self.observe(seq)
        self.assertEqual(out[0]["from_core"],large+1)
        self.assertEqual(out[0]["to_core"],large-1)
        self.assertEqual(out[0]["signed_minimum"],-2)
        self.assertEqual(out[1]["first_core_tick"],1)

    def test_zero_band_uses_both_sides_of_a_nearby_plane(self):
        out=self.observe([frame(0,[0.],plane=1e-20),frame(1,[2e-20],plane=1e-20)], w=0.)
        self.assertEqual(out[0]["signed_minimum"],1)
        self.assertEqual(out[0]["last_departure_core_tick"],0)

    def test_invalid_temporal_or_cohort_support(self):
        for seq in [[frame(2,[.2]),frame(2,[.3])], [frame(2,[.2]),frame(3,[.2],ids=[8])]]:
            with self.assertRaises(ValueError):
                self.observe(seq)
        with self.assertRaises(ValueError):
            self.observe([frame(1,[.5])],gap=0)
