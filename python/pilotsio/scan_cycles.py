"""Integrate observables along one measured outward and return scan."""

from typing import NamedTuple

import numpy as np

from .exposure import _real_array


class ScanCycle(NamedTuple):
    """Increasing drive edges, one-sided branch openings, and oriented areas."""

    drive_edges: np.ndarray
    opening_left: np.ndarray
    opening_right: np.ndarray
    signed_area: np.ndarray
    positive_area: np.ndarray
    negative_area: np.ndarray


def _branch_endpoints(drive, values, left, right, edges):
    # Each original moving segment has its own endpoint samples. This keeps
    # both sides of a constant-drive dwell or a recorded response jump.
    k = np.searchsorted(drive[right], edges[:-1], side="right")
    lo, hi = left[k], right[k]
    width = drive[hi] - drive[lo]
    extra_axes = (slice(None),) + (None,) * (values.ndim - 1)

    def interpolate(x):
        t = ((x - drive[lo]) / width)[extra_axes]
        return (1.0 - t) * values[lo] + t * values[hi]

    return interpolate(edges[:-1]), interpolate(edges[1:])


def integrate_scan_cycle(times, drive, observations):
    """Integrate one closed scan of drive, piecewise-linear on each moving leg.

    Arrays follow acquisition order. Observations can have any trailing axes.
    Drive must end at its starting value after exactly one change in direction,
    excluding stationary samples. Times may repeat only at fixed drive.
    A fixed-drive dwell or instantaneous jump contributes zero path area. Its
    two endpoint responses remain attached to the two moving segments.

    Opening is increasing-leg response minus decreasing-leg response. Positive
    and negative areas (the latter nonpositive) integrate its positive and
    negative parts separately, splitting at every linear zero crossing.
    Their sum equals the oriented path integral of response against drive,
    with units of response times drive. No closing response is inferred.
    """
    t = _real_array(times, "times")
    x = _real_array(drive, "drive")
    y = _real_array(observations, "observations")
    if t.ndim != 1 or x.ndim != 1 or x.shape != t.shape or x.size < 3:
        raise ValueError("times and drive must be equal-length vectors with at least three entries")
    if y.ndim < 1 or y.shape[0] != x.size or y.size == 0:
        raise ValueError("observations must have time as their first axis and be nonempty")
    dt, dx = np.diff(t), np.diff(x)
    if np.any(dt < 0) or np.any((dt == 0) & (dx != 0)):
        raise ValueError("times must increase on moving segments and cannot decrease")
    moving = np.sign(dx[dx != 0])
    if x[-1] != x[0] or np.count_nonzero(np.diff(moving)) != 1:
        raise ValueError("drive must return to its starting value with exactly one reversal")
    edges = np.unique(x)
    up = np.flatnonzero(dx > 0)
    down = np.flatnonzero(dx < 0)[::-1]
    up_l, up_r = _branch_endpoints(x, y, up, up + 1, edges)
    down_l, down_r = _branch_endpoints(x, y, down + 1, down, edges)
    left, right = up_l - down_l, up_r - down_r
    width = np.diff(edges).reshape((-1,) + (1,) * (y.ndim - 1))
    p0, p1 = np.maximum(left, 0), np.maximum(right, 0)
    n0, n1 = np.maximum(-left, 0), np.maximum(-right, 0)
    # On a crossing the two clipped triangles occupy different fractions of
    # the interval. A trapezoid of clipped endpoint values overcounts both.
    cross = ((left < 0) & (right > 0)) | ((left > 0) & (right < 0))
    p, n = np.maximum(p0, p1), np.maximum(n0, n1)
    scale = np.maximum(p, n)
    ps = np.divide(p, scale, out=np.zeros_like(p), where=cross)
    ns = np.divide(n, scale, out=np.zeros_like(n), where=cross)
    pf = np.divide(ps, ps + ns, out=np.zeros_like(ps), where=cross)
    nf = np.divide(ns, ps + ns, out=np.zeros_like(ns), where=cross)
    pos = np.sum(width * np.where(cross, (0.5 * p) * pf, 0.5 * p0 + 0.5 * p1), axis=0)
    neg = -np.sum(width * np.where(cross, (0.5 * n) * nf, 0.5 * n0 + 0.5 * n1), axis=0)
    if not np.all(np.isfinite(pos)) or not np.all(np.isfinite(neg)):
        raise ValueError("scan area exceeds floating point range")
    return ScanCycle(edges, left, right, pos + neg, pos, neg)
