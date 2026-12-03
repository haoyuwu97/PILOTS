"""Observe a joint discrete state before, at, and after each sampled time."""

import argparse
from collections import Counter, deque
from collections.abc import Mapping
import json
from numbers import Integral
from pathlib import Path

from .frames import _token
from .sampling import _integer


def _state(values):
    if not isinstance(values, Mapping) or not values:
        raise ValueError("supply named categorical state channels at each time")
    state = {}
    for name, value in values.items():
        name = _token(name, "channel name")
        if isinstance(value, str):
            state[name] = _token(value, "state label")
        elif isinstance(value, Integral) and not isinstance(value, bool):
            state[name] = int(value)
        else:
            raise ValueError("a state channel must have an integer or string label")
    return state


def _nearest(candidates, target, tolerance):
    if not candidates:
        return None
    best = min(candidates, key=lambda item: (abs(item[0] - target), item[0]))
    return best if abs(best[0] - target) <= tolerance else None


def iter_lagged_contexts(observations, *, tick_unit, past_lag, future_lag,
                         tolerance=0, max_gap=None):
    """Stream (history_id, tick, state_mapping) tuples from ONE trajectory.

    Emit every middle observation, even when either endpoint is missing.
    Each endpoint is a strictly earlier/later observation nearest the target
    tick within the inclusive tolerance. Ties use the earlier tick. With
    max_gap, an adjacent gap exceeding that many ticks starts a new segment.
    Missing endpoints never enter a transition count. Overlapping contexts
    share observations. Memory scales with the points in the lag horizon.
    """
    tick_unit = _token(tick_unit, "tick unit")
    past_lag = _integer(past_lag, "past lag")
    future_lag = _integer(future_lag, "future lag")
    tolerance = _integer(tolerance, "tolerance")
    if min(past_lag, future_lag) <= 0 or tolerance < 0:
        raise ValueError("lags must be positive and tolerance nonnegative")
    if max_gap is not None and _integer(max_gap, "maximum gap") <= 0:
        raise ValueError("maximum gap must be positive")

    prior, pending = deque(), deque()
    previous = history = names = None
    segment = 0

    def emit(wait, future):
        previous_state, middle = wait
        return dict(history_id=history, tick_unit=tick_unit, segment=segment,
                    past_tick=previous_state[0] if previous_state else None,
                    past=previous_state[1].copy() if previous_state else None,
                    tick=middle[0], state=middle[1].copy(),
                    future_tick=future[0] if future else None,
                    future=future[1].copy() if future else None)

    def finish(last):
        while pending:
            wait = pending.popleft()
            tick = wait[1][0]
            candidates = [last] if last[0] > tick else []
            yield emit(wait, _nearest(candidates, tick + future_lag, tolerance))

    for label, tick, values in observations:
        label = _token(label, "history ID")
        tick = _integer(tick, "tick")
        current = (tick, _state(values))
        if previous is None:
            history = label
            names = current[1].keys()
        else:
            if label != history or current[1].keys() != names:
                raise ValueError("supply one history with identical state channels")
            if tick <= previous[0]:
                raise ValueError("observation ticks must strictly increase")
            if max_gap is not None and tick - previous[0] > max_gap:
                yield from finish(previous)
                prior.clear()
                previous = None
                segment += 1
        # At first target crossing, the immediate bracketing observations
        # suffice for the forward match, including interpolation ties.
        while pending and pending[0][1][0] + future_lag <= tick:
            wait = pending.popleft()
            middle_tick = wait[1][0]
            candidates = [current]
            if previous and previous[0] > middle_tick:
                candidates.append(previous)
            yield emit(wait, _nearest(candidates, middle_tick + future_lag, tolerance))
        target = tick - past_lag
        while len(prior) >= 2 and prior[1][0] <= target:
            prior.popleft()
        candidates = [prior[0]] if prior else []
        if len(prior) >= 2:
            candidates.append(prior[1])
        pending.append((_nearest(candidates, target, tolerance), current))
        prior.append(current)
        previous = current
    if previous:
        yield from finish(previous)


def summarize_lagged_contexts(observations, **options):
    """Return matched-state counts and conditional probabilities on common support."""
    counts = Counter()
    support = Counter()
    given_past = Counter()
    next_state = Counter()
    central = Counter()
    names = history = None
    for item in iter_lagged_contexts(observations, **options):
        if names is None:
            names = sorted(item["state"])
            history = item["history_id"]
        has_past, has_future = item["past"] is not None, item["future"] is not None
        support[has_past, has_future] += 1
        if has_past and has_future:
            past, middle, future = [
                tuple(item[key][name] for name in names)
                for key in ("past", "state", "future")]
            counts[past, middle, future] += 1
            given_past[past, middle] += 1
            next_state[middle, future] += 1
            central[middle] += 1
    # Insertion order follows first observation, including mixed label types.
    rows = [dict(past=past, state=middle, future=future, count=count,
                 past_state_support=given_past[past, middle],
                 state_support=central[middle],
                 probability_given_past=count / given_past[past, middle],
                 probability_given_state=next_state[middle, future] / central[middle])
            for (past, middle, future), count in counts.items()]
    return dict(schema="pilotsio.lagged_context.v1", history_id=history,
                channels=names or [], tick_unit=options["tick_unit"],
                past_lag=options["past_lag"], future_lag=options["future_lag"],
                tolerance=options.get("tolerance", 0), max_gap=options.get("max_gap"),
                matched=support[True, True], no_past=support[False, True],
                no_future=support[True, False], no_endpoints=support[False, False],
                transitions=rows)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path, help="JSONL objects with history_id, tick, state")
    cli.add_argument("--tick-unit", required=True)
    cli.add_argument("--past-lag", type=int, required=True)
    cli.add_argument("--future-lag", type=int, required=True)
    cli.add_argument("--tolerance", type=int, default=0)
    cli.add_argument("--max-gap", type=int)
    cli.add_argument("--summary", action="store_true", help="sparse conditional count table")
    args = cli.parse_args()
    try:
        with args.input.open(encoding="utf8") as stream:
            records = (json.loads(line) for line in stream)
            observations = ((r["history_id"], r["tick"], r["state"]) for r in records)
            options = dict(tick_unit=args.tick_unit, past_lag=args.past_lag,
                           future_lag=args.future_lag, tolerance=args.tolerance,
                           max_gap=args.max_gap)
            if args.summary:
                print(json.dumps(summarize_lagged_contexts(observations, **options)))
            else:
                for item in iter_lagged_contexts(observations, **options):
                    print(json.dumps(item))
    except (OSError, KeyError, TypeError, ValueError) as error:
        cli.error(str(error))


if __name__ == "__main__":
    main()
