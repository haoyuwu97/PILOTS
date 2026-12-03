"""Sharp bounds on two-time regional membership changes in a fixed population."""

from typing import NamedTuple

import numpy as np


class ExchangeBounds(NamedTuple):
    """Inclusive integer bounds. Entry and exit counts vary together."""
    net_in: np.ndarray
    entries_min: np.ndarray
    entries_max: np.ndarray
    exits_min: np.ndarray
    exits_max: np.ndarray
    changed_min: np.ndarray
    changed_max: np.ndarray


def _counts(values, name):
    data = np.asarray(values)
    if data.dtype.kind not in "iu":
        raise ValueError(f"{name} must contain observed integer counts")
    if np.any(data < 0) or (
        data.dtype.kind == "u" and np.any(data > np.uint64(np.iinfo(np.int64).max))
    ):
        raise ValueError(f"{name} must contain nonnegative signed-64-bit counts")
    return data.astype(np.int64, copy=False)


def endpoint_exchange_bounds(initial_inside, final_inside, population):
    """Bound particle membership changes between two observed configurations.

    The same distinguishable particles must be present at both endpoints.
    initial_inside and final_inside have identical shapes. Each element is
    an integer count for one region and cohort (e.g. a frame pair/species).
    population is its total cohort size, either scalar or the same shape.

    All feasible entry counts are the integers from entries_min to
    entries_max. For each such entry count, exits equal entries - net_in.
    The number with different membership changes in steps of two from
    changed_min to changed_max. Intermediate recrossings are unobserved.
    """
    start = _counts(initial_inside, "initial_inside")
    end = _counts(final_inside, "final_inside")
    total = _counts(population, "population")
    if start.shape != end.shape:
        raise ValueError("initial and final counts must have identical shapes")
    if total.ndim and total.shape != start.shape:
        raise ValueError("population must be scalar or match the count shape")
    if np.any(start > total) or np.any(end > total):
        raise ValueError("regional count exceeds its population")

    net = end - start
    entries_min = np.maximum(net, 0)
    entries_max = np.minimum(end, total - start)
    exits_min = np.maximum(-net, 0)
    exits_max = np.minimum(start, total - end)
    return ExchangeBounds(net, entries_min, entries_max, exits_min, exits_max,
                          entries_min + exits_min, entries_max + exits_max)
