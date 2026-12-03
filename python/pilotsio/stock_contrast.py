"""Paired changes of bin-resolved species stocks in a union of observed regions."""

import argparse
from collections.abc import Mapping
import json
from numbers import Real
from pathlib import Path

import numpy as np

from .frames import _token
from .sampling import _integer


def _region_mask(regions, n_bins):
    mask = np.zeros(n_bins, dtype=bool)
    for first, stop in regions:
        first = _integer(first, "first bin")
        stop = _integer(stop, "exclusive final bin")
        if not 0 <= first < stop <= n_bins:
            raise ValueError("invalid half-open region bounds")
        mask[first:stop] = True
    if not mask.any():
        raise ValueError("supply at least one nonempty region")
    return mask


def summarize_stock_changes(ticks, counts, *, regions, pairs, weights, history_id,
                            tick_unit, signal_unit):
    """Return observed changes and their finite-population covariance in one history.

    counts maps disjoint particle types to synchronous integer (frame, bin)
    arrays on one fixed bin coordinate. A site belongs to exactly one native
    bin. regions contains half-open bin intervals; overlapping cells contribute
    once. pairs contains distinct ordered (origin, endpoint) row-index pairs.
    They can overlap or share endpoints. Each pair receives equal weight.
    weights maps each type to its signed signal per counted site, expressed
    in signal_unit. Rows, species counts and signed increments must be from the
    same physical realization. The caller identifies its region, species, model
    and source. The reported variance describes the actual paired changes.
    """
    history_id = _token(history_id, "history ID")
    tick_unit = _token(tick_unit, "tick unit")
    signal_unit = _token(signal_unit, "signal unit")
    times = [_integer(tick, "observation tick") for tick in ticks]
    if len(times) < 2 or any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError("supply at least two strictly increasing ticks")
    if not isinstance(counts, Mapping) or not counts or not isinstance(weights, Mapping):
        raise ValueError("supply named counts and weights")
    if counts.keys() != weights.keys():
        raise ValueError("weights must name exactly the count channels")
    labels = [_token(name, "channel name") for name in counts]
    coefficients = [weights[name] for name in labels]
    if any(isinstance(w, (bool, np.bool_)) or not isinstance(w, Real)
           for w in coefficients):
        raise ValueError("weights must be real numbers")
    coefficients = np.asarray(coefficients, dtype=float)
    if not np.isfinite(coefficients).all():
        raise ValueError("weights must be finite")

    size = None
    stocks = []
    for name in labels:
        a = np.asarray(counts[name])
        if a.ndim != 2 or a.shape[0] != len(times) or a.dtype.kind not in "iu" or (a < 0).any():
            raise ValueError("each channel requires nonnegative integer counts for every frame and bin")
        if size is None:
            size = a.shape[1]
            mask = _region_mask(regions, size)
        if a.shape[1] != size:
            raise ValueError("channels must have identical native bins")
        # Promote before summation to avoid fixed-width histogram overflow.
        stocks.append(a[:, mask].sum(axis=1, dtype=object))
    rows = []
    seen = set()
    for start, end in pairs:
        start = _integer(start, "origin index")
        end = _integer(end, "endpoint index")
        if not 0 <= start < end < len(times) or (start, end) in seen:
            raise ValueError("supply distinct forward pairs within this history")
        seen.add((start, end))
        rows.append((start, end))
    if not rows:
        raise ValueError("no eligible pairs")
    origins, endpoints = np.array(rows, dtype=np.intp).T
    counts_by_frame = np.column_stack(stocks)
    changes = counts_by_frame[endpoints] - counts_by_frame[origins]
    # Center only after exact integer subtraction. This preserves unit changes
    # in a large but nearly constant stock.
    with np.errstate(over="ignore", invalid="ignore"):
        values = changes.astype(float)
        centered = values - values.mean(axis=0)
        covariance = centered.T @ centered / len(rows)
        signals = values @ coefficients
        weighted_variance = signals.var()
    if not (np.isfinite(covariance).all() and np.isfinite(signals).all()
            and np.isfinite(weighted_variance)):
        raise ValueError("signal or covariance exceeds the floating-point range")
    return dict(schema="pilotsio.stock_contrast.v1", history_id=history_id,
                tick_unit=tick_unit, signal_unit=signal_unit, channels=labels,
                weights=coefficients.tolist(), selected_bins=np.flatnonzero(mask).tolist(),
                pair_indices=rows, tick_pairs=[(times[a], times[b]) for a, b in rows],
                distinct_observation_count=len(set(origins) | set(endpoints)),
                changes=changes.tolist(), signal_changes=signals.tolist(),
                count_covariance=covariance.tolist(), signal_variance=float(weighted_variance))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("input", type=Path, help="JSON object with the arguments to summarize_stock_changes")
    args = cli.parse_args()
    try:
        result = summarize_stock_changes(**json.loads(args.input.read_text(encoding="utf-8")))
        print(json.dumps(result, allow_nan=False))
    except (OSError, ValueError, TypeError, OverflowError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
