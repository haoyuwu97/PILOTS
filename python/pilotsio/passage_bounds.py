"""Sharp gross core-passage bounds from time-ordered anonymous counts."""
from itertools import tee
from typing import NamedTuple

from .buffered_passages import _quantity, iter_buffered_passages


class GrossPassageBounds(NamedTuple):
    time: float
    segment: int
    minimum: int
    maximum: int


def _maximum_step(states, first, second, total):
    """Advance a DP indexed by (last visited first, never visited either)."""
    remaining = total - first - second
    best = {}
    for (old_first, unseen), score in states.items():
        old_second = total - old_first - unseen
        for new_first in range(min(unseen, first) + 1):
            # Each initially unseen particle visits a core for free.
            for new_second in range(max(0, unseen-new_first-remaining),
                                    min(unseen-new_first, second) + 1):
                unknown = unseen - new_first - new_second
                known_first = first - new_first
                known_second = second - new_second
                for last_first in range(first, total-second-unknown + 1):
                    # inward - outward equals the increase among known particles.
                    delta = last_first - old_first - new_first
                    outward = min(old_first, known_second, old_second-delta,
                                  known_first-delta)
                    if outward < max(0, -delta):
                        continue
                    candidate = score + 2*outward + delta
                    key = (last_first, unknown)
                    if candidate > best.get(key, -1):
                        best[key] = candidate
    return best


def iter_gross_passage_bounds(frames, *, total, max_gap=None):
    """Bound observed changes of last-visited core for a fixed integer population.

    Frames contain (time, first-core count, second-core count). The cores are
    disjoint. A particle between the cores retains its last observed core. A
    first-ever core visit is free. Each particle can add at most one event per
    saved frame. The maximum allows arbitrary identity matching with no speed
    constraint. Both limits are attainable at each prefix; prefix-extremizing
    matchings need not agree. Neither bounds motion between saved frames.
    Pass a positive max_gap to restart this memory at observation gaps.
    Use separate calls for different histories, populations or coordinates.
    State count and update cost grow with the number of particles in the
    unassigned band; this routine is intended for narrow bands.
    """
    total = _quantity(total, True)
    # The lower-bound observer validates times, counts, gap and total.
    for_lower, for_upper = tee(frames)
    minima = iter_buffered_passages(for_lower, total=total, max_gap=max_gap)
    segment = None
    completed = 0
    states = {}
    for lower, (_, first, second) in zip(minima, for_upper):
        if segment != lower.segment:
            completed += max(states.values(), default=0)
            states = {(int(first), int(total-first-second)): 0}
            segment = lower.segment
        else:
            states = _maximum_step(states, int(first), int(second), total)
        yield GrossPassageBounds(lower.time, segment, lower.to_first+lower.to_second,
                                 completed + max(states.values()))
