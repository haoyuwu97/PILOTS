"""Bracket observed occupied runs in an anonymous regional count series."""
from dataclasses import dataclass
from typing import Optional

from .frames import _token
from .sampling import _integer


@dataclass(frozen=True)
class OccupancyRun:
    """A consecutive set of sampled counts at or above the threshold."""

    history_id: str
    tick_unit: str
    segment: int
    first_tick: int
    last_tick: int
    samples: int
    peak_count: int
    previous_below_tick: Optional[int]
    next_below_tick: Optional[int]
    left_boundary: str
    right_boundary: str


def iter_occupancy_runs(observations, *, tick_unit, threshold=1, max_gap=None):
    """Yield occupied runs for one ordered history of (history_id, tick, count).

    A below-threshold record brackets the neighboring observed entry or exit.
    History boundaries and gaps exceeding max_gap censor the corresponding
    side. Each record reports its preceding and following below-threshold
    ticks when available. No interpolation or particle tracking is applied.
    Counts can fall below threshold and return between recorded samples.
    """
    unit = _token(tick_unit, "tick unit")
    threshold = _integer(threshold, "threshold")
    if threshold < 1:
        raise ValueError("threshold must be positive")
    if max_gap is not None:
        max_gap = _integer(max_gap, "maximum gap")
        if max_gap < 1:
            raise ValueError("maximum gap must be positive")

    history = previous = prior_below = first = None
    segment = samples = peak = 0
    left = "history_start"

    def finish(next_below, right):
        return OccupancyRun(history, unit, segment, first, previous, samples,
                            peak, prior_below, next_below, left, right)

    for label, tick, count in observations:
        label = _token(label, "history ID")
        tick = _integer(tick, "tick")
        count = _integer(count, "occupancy count")
        if count < 0:
            raise ValueError("occupancy count must be nonnegative")
        if previous is not None:
            if label != history or tick <= previous:
                raise ValueError("one history with strictly increasing ticks is required")
            if max_gap is not None and tick - previous > max_gap:
                if first is not None:
                    yield finish(None, "gap")
                segment += 1
                first = prior_below = None
                left = "gap"
        history = label
        if count >= threshold:
            if first is None:
                first, samples, peak = tick, 0, count
            samples += 1
            peak = max(peak, count)
        else:
            if first is not None:
                yield finish(tick, "observed")
            first = None
            prior_below = tick
            left = "observed"
        previous = tick
    if first is not None:
        yield finish(None, "history_end")
