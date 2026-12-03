"""Observe ID-resolved core-to-core passages of a periodic moving plane."""

import argparse
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np

from .frames import _token
from .periodic_faces import _real
from .plane_crossings import PlaneFrame, _frame
from .sampling import _integer


@dataclass
class _Track:
    core: int = None
    first_core_tick: int = None
    last_core_tick: int = None
    last_direction: int = 0
    arrivals: int = 0
    traversals: int = 0
    reversals: int = 0


def iter_core_passages(observations, *, half_width, tick_unit, max_gap=None):
    """Yield bounded passage records and a sampling summary per ID and segment.

    Each observation is (history_id, integer tick, PlaneFrame). Fractions and
    signed integer images follow periodic_plane_crossings. Relative to the
    lifted moving plane, core k occupies [k+w,k+1-w) in periods. A sample in
    the excluded band leaves the most recent observed core unchanged. A move
    to another core certifies at least abs(new-old) complete band traversals
    between the last sample in the earlier core and the first in the new one.
    A reversal is a change in sign of successive witnessed moves by that ID.

    Every history has a fixed ID cohort. Gaps longer than max_gap start a new
    observation segment. A segment ending in a gap or at the end of the data
    right-censors the wait for a further observed change. Initial residence has
    unknown age. Sparse observations cannot give actual first-passage times
    or rule out reversals inside a bracket. Memory scales with cohort size.
    """
    width = _real(half_width, "band half-width")
    if width.ndim != 0 or not 0 <= width < .5:
        raise ValueError("half_width must lie in [0, 0.5) periods")
    w = float(width)
    tick_unit = _token(tick_unit, "tick unit")
    if max_gap is not None:
        max_gap = _integer(max_gap, "maximum gap")
        if max_gap <= 0:
            raise ValueError("maximum gap must be positive")
    tracks = {}
    history = last = start = None
    segment = sample_count = 0

    def summaries(reason):
        for pid, state in tracks.items():
            yield dict(kind="segment", history_id=history, tick_unit=tick_unit, segment=segment,
                       id=pid, first_tick=start, last_tick=last, samples=sample_count,
                       first_core_tick=state.first_core_tick, last_core_tick=state.last_core_tick,
                       arrivals=state.arrivals, minimum_traversals=state.traversals,
                       reversals=state.reversals, ended_by=reason)

    for tag, tick, frame in observations:
        tag = _token(tag, "history ID")
        tick = _integer(tick, "tick")
        ids, fraction, image = _frame(frame)
        if last is not None:
            if tag != history or tick <= last:
                raise ValueError("one history and strictly increasing ticks required")
            if set(ids) != tracks.keys():
                raise ValueError("particle ID cohort changed")
        if last is None or (max_gap is not None and tick-last > max_gap):
            if last is not None:
                yield from summaries("gap")
                segment += 1
            tracks = {int(pid): _Track() for pid in ids}
            history, start, sample_count = tag, tick, 0
        sample_count += 1
        # Compare wrapped fractions against the band before adding integer
        # images. This keeps image indices exact even beyond float precision.
        floor = np.floor(fraction).astype(np.int64)
        left_distance = fraction-floor
        right_distance = (floor+1)-fraction
        valid = (left_distance >= w) & (right_distance > w)
        for pid, im, k, keep in zip(ids, image, floor, valid):
            if not keep:
                continue
            pid = int(pid)
            core = int(im)+int(k)
            state = tracks[pid]
            if state.core is None:
                state.first_core_tick = tick
            elif core != state.core:
                delta = core-state.core
                direction = 1 if delta > 0 else -1
                reversal = state.last_direction == -direction
                state.arrivals += 1
                state.traversals += abs(delta)
                state.reversals += int(reversal)
                yield dict(kind="passage", history_id=history, tick_unit=tick_unit, segment=segment,
                           id=pid, last_departure_core_tick=state.last_core_tick,
                           arrival_core_tick=tick, from_core=state.core, to_core=core,
                           signed_minimum=delta, arrival_number=state.arrivals,
                           reverses_previous=reversal)
                state.last_direction = direction
            state.core, state.last_core_tick = core, tick
        last = tick
    if last is not None:
        yield from summaries("end")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("frames", type=Path, help="JSON lines with history_id, tick and PlaneFrame fields")
    cli.add_argument("--half-width", type=float, required=True, help="one-sided band width in periods")
    cli.add_argument("--tick-unit", required=True)
    cli.add_argument("--max-gap", type=int)
    args = cli.parse_args()

    def read(stream):
        for line in stream:
            obj = json.loads(line)
            tag, t = obj.pop("history_id"), obj.pop("tick")
            yield tag, t, PlaneFrame(**obj)

    try:
        with args.frames.open(encoding="utf8") as source:
            for record in iter_core_passages(read(source), half_width=args.half_width,
                                             tick_unit=args.tick_unit, max_gap=args.max_gap):
                print(json.dumps(record, allow_nan=False))
    except (KeyError, ValueError, TypeError, OSError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
