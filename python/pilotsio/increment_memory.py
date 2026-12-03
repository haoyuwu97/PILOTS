"""Time-ordered covariance of two observed inventory increments in one history."""

import argparse
from collections.abc import Mapping
import json
from pathlib import Path

import numpy as np

from .frames import _token
from .sampling import _integer, match_lagged_frames


def match_increment_windows(ticks, *, duration, gap, tolerance):
    """Match two forward windows of the requested duration, with a gap between.

    The caller supplies strictly increasing ticks for one history. Each leg is
    matched to the nearest observation within an inclusive tolerance, starting
    from the actual matched end of the preceding leg. Ties use the earlier
    observation. Gap zero means a shared boundary observation exactly. A
    positive gap always requires distinct observations. Return (a,b,c,d) row
    indices with a<b<=c<d. Missing matches exclude the origin.
    """
    ticks = list(ticks)
    gap = _integer(gap, "gap")
    if gap < 0:
        raise ValueError("gap must be nonnegative")
    history = ["series"] * len(ticks)

    def matches(delta):
        return {p.origin: p.endpoint for p in match_lagged_frames(
            ticks, history, lag=delta, tolerance=tolerance)}

    ends = matches(duration)
    gaps = matches(gap) if gap else None
    windows = []
    for a, b in ends.items():
        c = gaps.get(b) if gaps is not None else b
        if c in ends:
            windows.append((a, b, c, ends[c]))
    return windows


def increment_covariance(ticks, counts, *, windows, history_id, tick_unit):
    """Summarize two ordered increments of one realizable multichannel path.

    One row per distinct origin with equal weight; overlapping rows may be
    dependent. C[i,j] is the centered population cross moment of the earlier
    change of channel i and later change of channel j (count squared).
    Unequal actual durations are retained. Counts are nonnegative integer
    inventories. Channels may include a common population in different regions.
    A single path assigns *all* shared observations consistently. For ambiguous
    assignments call separately on each complete feasible path before computing
    scalar bounds. Elementwise matrix extrema need not coexist in one path.
    """
    history_id = _token(history_id, "history ID")
    tick_unit = _token(tick_unit, "tick unit")
    ticks = [_integer(x, "tick") for x in ticks]
    if not ticks or any(b <= a for a, b in zip(ticks, ticks[1:])):
        raise ValueError("observation ticks must strictly increase")
    if not isinstance(counts, Mapping) or not counts:
        raise ValueError("supply named synchronous count channels")
    labels = [_token(k, "channel name") for k in counts]
    pairs = []
    seen = set()
    for a, b, c, d in windows:
        a, b, c, d = (_integer(i, "window index") for i in (a, b, c, d))
        if not 0 <= a < b <= c < d < len(ticks) or a in seen:
            raise ValueError("supply distinct origins and ordered windows in this history")
        seen.add(a)
        pairs.append((a, b, c, d))
    if len(pairs) < 2:
        raise ValueError("at least two matched origins required")
    a, b, c, d = np.asarray(pairs, dtype=np.intp).T
    early, late = [], []
    early_base, late_base = [], []
    for label in labels:
        x = np.asarray(counts[label])
        if x.ndim != 1 or len(x) != len(ticks) or x.dtype.kind not in "ui" or (x < 0).any():
            raise ValueError("each channel requires a nonnegative integer count at every tick")
        # Preserve both unsigned decrease and a one-site change on a large
        # inventory. Nonnegative signed int64 inputs subtract without overflow.
        dtype = object if x.dtype.kind == "u" and x.dtype.itemsize == 8 else np.int64
        x = x.astype(dtype, copy=False)
        left, right = x[b] - x[a], x[d] - x[c]
        # Remove a common increment before floating conversion as well. This
        # preserves a one-count contrast even when every increment is huge.
        early_base.append(int(left[0]))
        late_base.append(int(right[0]))
        early.append(left.astype(object) - early_base[-1])
        late.append(right.astype(object) - late_base[-1])
    u = np.asarray(early, dtype=float)
    v = np.asarray(late, dtype=float)
    umean, vmean = u.mean(axis=1), v.mean(axis=1)
    uc, vc = u - umean[:, None], v - vmean[:, None]
    cross = uc @ vc.T / len(pairs)
    return dict(schema="pilotsio.increment_covariance.v1", history_id=history_id,
                tick_unit=tick_unit, channels=labels, origins=len(pairs),
                index_windows=pairs, tick_windows=[[ticks[i] for i in q] for q in pairs],
                early_mean=(umean + early_base).tolist(), late_mean=(vmean + late_base).tolist(),
                early_variance=(uc*uc).mean(axis=1).tolist(),
                late_variance=(vc*vc).mean(axis=1).tolist(),
                cross_covariance=cross.tolist())


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path, help="JSON with ticks, counts, history_id, tick_unit, duration, gap and tolerance")
    args = cli.parse_args()
    try:
        config = json.loads(args.input.read_text(encoding="utf-8"))
        opts = {k: config.pop(k) for k in ("duration", "gap", "tolerance")}
        windows = match_increment_windows(config["ticks"], **opts)
        print(json.dumps(increment_covariance(**config, windows=windows), allow_nan=False))
    except (KeyError, OSError, ValueError, TypeError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
