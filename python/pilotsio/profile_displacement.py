"""Conservative one-dimensional monotone coupling of two cell-average densities."""

from dataclasses import dataclass

import numpy as np

from .periodic_faces import _edges, _real


def _positive_cells(edges, density, name):
    values = _real(density, name)
    if values.shape != (len(edges) - 1,) or (values < 0).any():
        raise ValueError(f"{name} requires one nonnegative density per cell")
    widths = np.diff(edges)
    masses = widths * values
    positive = values > 0
    running = np.cumsum(masses[positive])
    if not running.size or not np.isfinite(running[-1]) or running[-1] <= 0:
        raise ValueError(f"{name} requires a finite positive total")
    knots = np.r_[0., running / running[-1]]
    if not np.all(np.diff(knots) > 0):
        raise ValueError(f"{name} contains a mass below cumulative numerical resolution")
    return running[-1], knots, edges[:-1][positive], edges[1:][positive]


def _quantile_ends(knots, left, right, common):
    # Left and right limits can differ at a gap in spatial support.
    i = np.searchsorted(knots[1:], common[:-1], side="right")
    width = knots[i + 1] - knots[i]
    lo = (common[:-1] - knots[i]) / width
    hi = (common[1:] - knots[i]) / width
    x0 = np.clip(left[i] + lo * (right[i] - left[i]), left[i], right[i])
    x1 = np.clip(left[i] + hi * (right[i] - left[i]), left[i], right[i])
    x1 = np.where(common[1:] == knots[i + 1], right[i], x1)
    return x0, x1, i


@dataclass(frozen=True)
class ProfileDisplacement:
    """Quantile segments join source and target at equal cumulative mass ranks."""

    mass_fraction_edges: np.ndarray
    source_left: np.ndarray
    source_right: np.ndarray
    target_left: np.ndarray
    target_right: np.ndarray
    mass: float
    signed_mean: float
    wasserstein_1: float
    wasserstein_2: float
    cell_only_lower_bound_1: float

    def cell_averages(self, fraction, edges):
        """Project the intermediate monotone-displacement path onto covering edges.

        The interpolation is linear in each quantile position. The returned
        densities have the input density units. Cells outside support are zero.
        """
        t = _real(fraction, "fraction")
        if t.ndim != 0 or not 0 <= t <= 1:
            raise ValueError("fraction must be a scalar in [0,1]")
        grid = _edges(edges, "output edges")
        if t == 1:
            left, right = self.target_left, self.target_right
        else:
            left = self.source_left + t * (self.target_left - self.source_left)
            right = self.source_right + t * (self.target_right - self.source_right)
        if grid[0] > left[0] or grid[-1] < right[-1]:
            raise ValueError("output grid truncates the displaced support")
        i = np.searchsorted(right, grid, side="right")
        cdf = self.mass_fraction_edges[i].copy()
        inside = (i < len(right))
        j = i[inside]
        width = right[j] - left[j]
        # A sub-ulp segment can collapse to one coordinate. searchsorted has
        # already assigned all of its mass at or to the right of that point.
        weight = np.divide(grid[inside] - left[j], width, out=np.zeros_like(width), where=width > 0)
        cdf[inside] += np.clip(weight, 0, 1) * np.diff(self.mass_fraction_edges)[j]
        return self.mass * np.diff(cdf) / np.diff(grid)


def couple_density_profiles(source, target, *, source_edges, target_edges):
    """Return monotone transport of two equal-stock densities on a real-valued line.

    Supply nonnegative, piecewise-constant **cell averages** and coordinates in
    one shared unit. Species, area, units and absolute coordinate reference must
    match. Total is the integral of density over length; stocks must agree
    within 1e-12 relative roundoff. Each normalized distance has length units.
    The result is for the open line (with finite observed support); periodic
    translations and molecular identities are not inferred.
    """
    source_edges = _edges(source_edges, "source edges")
    target_edges = _edges(target_edges, "target edges")
    with np.errstate(over="ignore"):
        span = max(source_edges[-1], target_edges[-1]) - min(source_edges[0], target_edges[0])
    if not np.isfinite(span):
        raise ValueError("combined spatial range exceeds numerical resolution")
    a = _positive_cells(source_edges, source, "source density")
    b = _positive_cells(target_edges, target, "target density")
    if not np.isclose(a[0], b[0], rtol=1e-12, atol=0):
        raise ValueError("source and target integrated stocks differ")
    q = np.union1d(a[1], b[1])
    dq = np.diff(q)
    al, ar, ai = _quantile_ends(*a[1:], q)
    bl, br, bi = _quantile_ends(*b[1:], q)
    dl, dr = bl - al, br - ar
    # A linear displacement can change sign inside a quantile interval.
    # Split its absolute integral into two triangles at the zero.
    lo, hi = np.abs(dl), np.abs(dr)
    scale = np.maximum(lo, hi)
    ratio = np.divide(np.minimum(lo, hi), scale, out=np.zeros_like(scale), where=scale > 0)
    crosses = np.signbit(dl) != np.signbit(dr)
    mean_abs = np.where(crosses, scale * .5 * (1 + ratio**2) / (1 + ratio), .5 * lo + .5 * hi)
    mean_shift = .5 * dl + .5 * dr
    # For a linear function, mean square = mean^2 + (end-start)^2 / 12.
    scale_all = float(scale.max())
    w2 = 0.
    if scale_all:
        rms2 = (mean_shift / scale_all)**2 + ((dr / scale_all - dl / scale_all)**2) / 12
        w2 = scale_all * np.sqrt(dq @ rms2)
    # With only cell membership known, each paired quantile may approach the
    # closest pair of points in its two cells. The ordered pairs are monotone.
    gap = np.maximum(0, np.maximum(b[2][bi] - a[3][ai], a[2][ai] - b[3][bi]))
    return ProfileDisplacement(q, al, ar, bl, br, float(a[0]), float(dq @ mean_shift),
                               float(dq @ mean_abs), float(w2), float(dq @ gap))
