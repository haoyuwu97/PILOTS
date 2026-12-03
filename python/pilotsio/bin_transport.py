"""Count minimum transport through registered histogram cuts at two sampling cadences."""

import argparse
from collections.abc import Mapping
import json
from pathlib import Path

import numpy as np

from .frames import _token
from .sampling import _integer


def iter_cut_transfers(frames, *, history_id, tick_unit, retained_ticks, cuts):
    """Yield one record per consecutive retained time, using every intervening frame.

    Each frame maps history_id, tick and counts. Counts maps a particle channel
    to its complete one-dimensional histogram of nonnegative site counts. A cut
    k encloses bins [k, end). Increasing that stock counts positive motion.
    The bin map and observed particle cohort must be fixed for this history.
    For a moving coordinate the interpretation is motion relative to that
    coordinate. For a folded axis the two physical sides remain pooled.

    The positive/negative variations are lower bounds on directional crossings
    for conserved, nonreacting sites. Endpoints alone can establish only their
    signed difference or its positive/negative parts. Missing out-and-back
    motion, opposing particles and unresolved spatial coordinates can leave
    both estimates below the actual number of crossings.
    """
    history_id = _token(history_id, "history ID")
    tick_unit = _token(tick_unit, "tick unit")
    ticks = [_integer(t, "retained tick") for t in retained_ticks]
    if len(ticks) < 2 or any(b <= a for a, b in zip(ticks, ticks[1:])):
        raise ValueError("retained ticks must be strictly increasing and contain the two endpoints")
    cuts = [_integer(k, "cut index") for k in cuts]
    if not cuts or cuts[0] <= 0 or any(b <= a for a, b in zip(cuts, cuts[1:])):
        raise ValueError("cuts must be positive, distinct and in increasing order")

    channels = None
    sizes = {}
    previous = totals = tick = None
    target = 1
    for frame in frames:
        if not isinstance(frame, Mapping) or frame.get("history_id") != history_id:
            raise ValueError("frame belongs to a different history")
        old_tick, tick = tick, _integer(frame.get("tick"), "frame tick")
        if old_tick is None and tick != ticks[0]:
            raise ValueError("first frame must be the first retained tick")
        if old_tick is not None and tick <= old_tick:
            raise ValueError("frame ticks must increase strictly")
        if target >= len(ticks) or tick > ticks[target]:
            raise ValueError("missing retained tick or frame outside the observation span")
        counts = frame.get("counts")
        if not isinstance(counts, Mapping) or not counts:
            raise ValueError("counts must map particle channels to one-dimensional histograms")
        if channels is None:
            channels = [_token(name, "channel name") for name in counts]
        if set(channels) != counts.keys():
            raise ValueError("histogram channels changed within the history")

        stocks = []
        current_totals = []
        for name in channels:
            a = np.asarray(counts[name])
            if a.ndim != 1 or a.dtype.kind not in "iu" or (a < 0).any():
                raise ValueError("histograms require nonnegative integer counts")
            if cuts[-1] >= a.size or a.size != sizes.setdefault(name, a.size):
                raise ValueError("cut outside the histogram or bin count changed")
            if a.size != sizes[channels[0]]:
                raise ValueError("registered channels must have the same bins")
            # Object accumulation keeps populations and unit increments exact
            # even when the sum of representable source counts exceeds int64.
            suffix = np.cumsum(a[::-1], dtype=object)[::-1]
            current_totals.append(suffix[0])
            stocks.append(suffix[cuts])
        if totals is not None and totals != current_totals:
            raise ValueError("particle-channel population changed")
        totals = current_totals
        stock = np.asarray(stocks, dtype=object)
        if previous is None:
            entry = np.zeros_like(stock)
            exit_ = np.zeros_like(stock)
            n_steps = 0
        else:
            delta = stock - previous
            entry += np.maximum(delta, 0)
            exit_ += np.maximum(-delta, 0)
            n_steps += 1
        previous = stock
        if tick == ticks[target]:
            yield dict(schema="pilotsio.bin_transport.v1", history_id=history_id,
                       tick_unit=tick_unit, start_tick=ticks[target-1], end_tick=tick,
                       fine_intervals=n_steps, cuts=cuts.copy(), channels=channels.copy(),
                       observed_entry_lower_bound=entry.tolist(),
                       observed_exit_lower_bound=exit_.tolist(), net_change=(entry-exit_).tolist())
            target += 1
            entry.fill(0)
            exit_.fill(0)
            n_steps = 0
    if target != len(ticks):
        raise ValueError("stream ended before the last retained tick")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("plan", type=Path, help="JSON with history_id, tick_unit, cuts and retained_ticks")
    cli.add_argument("frames", type=Path, help="JSON lines with history_id, tick and counts")
    args = cli.parse_args()
    try:
        plan = json.loads(args.plan.read_text(encoding="utf-8"))
        with args.frames.open(encoding="utf-8") as stream:
            for row in iter_cut_transfers((json.loads(line) for line in stream), **plan):
                print(json.dumps(row, allow_nan=False))
    except (OSError, ValueError, TypeError, OverflowError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
