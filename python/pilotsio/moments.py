"""Discrete depth moments for one species in one uniformly meshed layer."""

import math
import operator

import numpy as np


def _number(value, name):
    if np.asarray(value).ndim != 0 or np.asarray(value).dtype.kind not in "iuf":
        raise ValueError(name + " must be a finite scalar")
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(name + " must be finite")
    return value


def _geometry(cells, width_nm):
    if isinstance(cells, (bool, np.bool_)):
        raise ValueError("cells must be a positive integer")
    try:
        n = operator.index(cells)
    except TypeError as exc:
        raise ValueError("cells must be a positive integer") from exc
    width = _number(width_nm, "width_nm")
    if n < 1 or width <= 0:
        raise ValueError("cells and width_nm must be positive")
    step = width / n
    low, high = step / 2, width - step / 2
    if not 0 < low <= high < width or (n > 1 and low == high):
        raise ValueError("cell centers cannot be represented")
    return n, step, low, high


def summarize(counts, *, width_nm):
    """Return (particle count, centroid in nm from the left layer edge).

    Fractional counts such as block means are allowed. A zero inventory
    has no centroid and returns (0.0, None).
    """
    a = np.asarray(counts)
    if a.ndim != 1 or a.dtype.kind not in "iuf":
        raise ValueError("expected a real vector of cell counts")
    n, step, low, high = _geometry(a.size, width_nm)
    a = a.astype(np.float64, copy=False)
    if not np.isfinite(a).all() or np.any(a < 0):
        raise ValueError("counts must be finite and nonnegative")
    with np.errstate(over="ignore"):
        mass = float(a.sum())
    if not math.isfinite(mass):
        raise ValueError("total count overflow")
    if mass == 0:
        return 0.0, None
    k = np.arange(n, dtype=float)
    p = a / mass
    m = p @ k
    # Evaluate from the closer end to preserve a small endpoint offset.
    depth = low + step * m if m <= (n - 1) / 2 else high - step * (p @ k[::-1])
    return mass, float(depth)


def reconstruct(total_count, centroid_nm, *, cells, width_nm):
    """Maximum-entropy counts on equal cells with the given two moments.

    The depth origin is local to the layer. Infeasible predictions raise
    ValueError. A zero inventory requires centroid_nm=None.
    """
    n, step, low, high = _geometry(cells, width_nm)
    mass = _number(total_count, "total_count")
    if mass < 0:
        raise ValueError("total_count must be nonnegative")
    if mass == 0:
        if centroid_nm is not None:
            raise ValueError("empty layer requires centroid_nm=None")
        return np.zeros(n)
    depth = _number(centroid_nm, "centroid_nm")
    if not low <= depth <= high:
        raise ValueError("centroid outside the hull of the cell centers")
    if depth == low or depth == high:
        out = np.zeros(n)
        out[0 if depth == low else -1] = mass
        return out

    reverse = depth - low > high - depth
    target = min(depth - low, high - depth) / step
    k = np.arange(n, dtype=float)
    # E[k] for weights exp(-beta*k) decreases with derivative -Var[k].
    def evaluate(beta):
        with np.errstate(under="ignore"):
            weights = np.exp(-beta * k)
        return k @ weights / weights.sum(), weights

    left, right = 0., 1.
    while evaluate(right)[0] > target:
        right *= 2.
    for _ in range(96):
        mid = (left + right) / 2
        mean, weights = evaluate(mid)
        if mean == target or mid in (left, right):
            break
        if mean > target:
            left = mid
        else:
            right = mid
    out = mass * (weights / weights.sum())
    if not np.isclose((out / mass).sum(), 1., atol=0, rtol=1.e-12):
        raise ValueError("inventory cannot be represented on this mesh")
    return out[::-1].copy() if reverse else out
