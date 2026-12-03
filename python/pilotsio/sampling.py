"""Select observed frames by budget or match a physical time lag within histories."""

import argparse
from bisect import bisect_left
from hashlib import sha256
import json
from numbers import Integral
from pathlib import Path
import re
from typing import NamedTuple


def _integer(value, name):
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise ValueError(f"{name} must be an integer")
    return int(value)


class LagPair(NamedTuple):
    """Original row indices of two observations and their actual integer time lag."""
    origin: int
    endpoint: int
    elapsed: int


def match_lagged_frames(ticks, history_ids, *, lag, tolerance):
    """Return one nearest future observation per eligible origin within its history.

    All times, lag and inclusive tolerance use the same caller-defined integer
    time unit. Histories may be interleaved, and each must increase strictly.
    Equal-distance ties use the earlier observation. The returned list follows
    the original order of origins. Endpoints may be shared by multiple origins.
    An origin without a match contributes no pair.
    """
    lag = _integer(lag, "lag")
    tolerance = _integer(tolerance, "tolerance")
    if lag <= 0 or tolerance < 0:
        raise ValueError("lag must be positive and tolerance nonnegative")
    if len(ticks) != len(history_ids):
        raise ValueError("ticks and history_ids must have the same length")

    groups = {}
    for index, (tick, history) in enumerate(zip(ticks, history_ids)):
        tick = _integer(tick, "time tick")
        if not isinstance(history, str) or not history or history != history.strip():
            raise ValueError("each history ID must be a nonempty trimmed string")
        times, indices = groups.setdefault(history, ([], []))
        if times and tick <= times[-1]:
            raise ValueError(f"times must increase within history {history!r} at index {index}")
        times.append(tick)
        indices.append(index)

    pairs = []
    for times, indices in groups.values():
        for i, tick in enumerate(times[:-1]):
            target = tick + lag
            right = bisect_left(times, target, lo=i + 1)
            if right == len(times):
                nearest = right - 1
            elif right > i + 1 and target - times[right - 1] <= times[right] - target:
                nearest = right - 1
            else:
                nearest = right
            if abs(times[nearest] - target) <= tolerance:
                pairs.append(LagPair(indices[i], indices[nearest], times[nearest] - tick))
    pairs.sort()
    return pairs


def _nearest_even(numerator, denominator):
    """Round an integer ratio to its nearest integer, using even at ties."""
    lower, remainder = divmod(numerator, denominator)
    twice = 2 * remainder
    if twice > denominator or (twice == denominator and lower % 2):
        return lower + 1
    return lower


def _indices(start, stop, budget, strategy):
    if strategy == "recent" or budget == 1:
        return list(range(stop - budget, stop))
    span = stop - start - 1
    return [start + _nearest_even(j * span, budget - 1) for j in range(budget)]


def _digest(identity):
    canonical = json.dumps(identity, sort_keys=True, separators=(",", ":"),
                           ensure_ascii=False).encode("utf-8")
    return sha256(canonical).hexdigest()


def _window(steps, start, stop, parent_id, source_sha256):
    if not isinstance(parent_id, str) or not parent_id or parent_id.strip() != parent_id:
        raise ValueError("parent_id must be a nonempty trimmed string")
    if not isinstance(source_sha256, str) or not re.fullmatch(r"[0-9a-f]{64}", source_sha256):
        raise ValueError("source_sha256 must be a lowercase SHA-256 digest")
    start = _integer(start, "start")
    stop = _integer(stop, "stop")
    if not 0 <= start < stop <= len(steps):
        raise ValueError("window requires 0 <= start < stop <= number of source frames")
    return start, stop


def _check_indices(indices, start, stop):
    if not indices or indices[0] < start or indices[-1] >= stop:
        raise ValueError("frame indices must be nonempty and inside the eligible window")
    if any(b <= a for a, b in zip(indices, indices[1:])):
        raise ValueError("frame indices must increase strictly")


def select_frames(steps, *, start, stop, budget, strategy, parent_id, source_sha256):
    """Return the ordered global indices, timestep IDs and SHA-256 of a selection.

    The zero-based parent window [start, stop) is contiguous in observation
    index. 'recent' takes its last budget frames. 'spaced' spans both endpoints
    at even index intervals with nearest-even rounding. Both take the last
    frame when budget is one. The input sequence may have unequal time gaps.
    """
    start, stop = _window(steps, start, stop, parent_id, source_sha256)
    budget = _integer(budget, "budget")
    if not 1 <= budget <= stop - start:
        raise ValueError("budget must be within the available window")
    if strategy not in ("recent", "spaced"):
        raise ValueError("strategy must be 'recent' or 'spaced'")

    indices = _indices(start, stop, budget, strategy)

    return _receipt(steps, start, stop, indices, strategy, parent_id, source_sha256)


def select_frame_indices(steps, *, frame_indices, start, stop, parent_id, source_sha256):
    """Record a fixed set of observed global indices in a half-open eligible window."""
    start, stop = _window(steps, start, stop, parent_id, source_sha256)
    indices = [_integer(v, "frame index") for v in frame_indices]
    _check_indices(indices, start, stop)
    return _receipt(steps, start, stop, indices, "explicit", parent_id, source_sha256)


def _receipt(steps, start, stop, indices, strategy, parent_id, source_sha256):
    # Check the time ordering of the whole window, including unsampled frames.
    ids = []
    previous = None
    for i in range(start, stop):
        step = _integer(steps[i], "step")
        if previous is not None and step <= previous:
            raise ValueError(f"timestep IDs must increase strictly inside the window at index {i}")
        if len(ids) < len(indices) and i == indices[len(ids)]:
            ids.append(step)
        previous = step

    identity = dict(parent_id=parent_id, source_sha256=source_sha256,
                    frame_indices=indices, step_ids=ids)
    return dict(identity, schema="pilotsio.frame_selection.v1",
                window_start=start, window_stop=stop, budget=len(indices),
                strategy=strategy, selection_sha256=_digest(identity))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("steps", type=Path, help="JSON array of observed integer timestep IDs")
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--stop", type=int, required=True, help="exclusive upper frame index")
    parser.add_argument("--budget", type=int, required=True)
    parser.add_argument("--strategy", choices=("recent", "spaced"), required=True)
    parser.add_argument("--parent-id", required=True)
    parser.add_argument("--source-sha256", required=True)
    args = vars(parser.parse_args())
    try:
        steps = json.loads(args.pop("steps").read_text(encoding="utf-8"))
        if not isinstance(steps, list):
            raise ValueError("steps must contain a JSON array")
        print(json.dumps(select_frames(steps, **args), ensure_ascii=False))
    except (OSError, ValueError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
