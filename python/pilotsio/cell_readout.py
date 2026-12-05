"""Integrate rectilinear cell averages against a tabulated depth response."""
from dataclasses import dataclass

import numpy as np

from .face_flux import _METRES
from .rectangular_transfer import RectangularGrid


@dataclass(frozen=True)
class CellReadout:
    """Integral per unit out-of-plane width, effective area and weighted mean.

    For input density C, units are [C] m², m² and [C], respectively.
    The dimensionless depth response need not have unit peak or integral.
    """
    integral_per_width: np.ndarray
    effective_area_m2: float
    weighted_mean: np.ndarray


def _coordinates(values, name):
    vector = np.asarray(values)
    if vector.ndim != 1 or vector.dtype.kind not in "iuf" or not np.isfinite(vector).all():
        raise ValueError(f"{name} must be a finite real coordinate or weight vector")
    return vector.astype(float)


def integrate_cell_response(values, *, grid, z_knots, response, x_interval=None):
    """Integrate field(z,x) on full or cropped x and tabulated z support.

    Supply a nonnegative dimensionless response at strictly increasing z_knots
    in grid units. Its continuation between knots is linear and it is zero
    outside them. All knots and the optional x interval must lie on the physical
    grid domain. For a step window give just its two endpoints with weights
    [1, 1]. Density is constant within a cell. Leading dimensions and complex
    phase are preserved; no periodic wrap, reflection or field interpolation.
    """
    if not isinstance(grid, RectangularGrid):
        raise TypeError("grid must be a RectangularGrid")
    if grid.length_unit not in _METRES:
        raise ValueError("Supported length units are m, cm, mm, um, nm and angstrom")
    z = _coordinates(z_knots, "z_knots")
    w = _coordinates(response, "response")
    if (z.size < 2 or np.any(np.diff(z) <= 0)
            or z[0] < grid.z_edges[0] or z[-1] > grid.z_edges[-1]):
        raise ValueError("z_knots must increase strictly within the grid")
    if w.size != z.size or np.any(w < 0) or not np.any(w > 0):
        raise ValueError("Supply one nonnegative response per knot with at least one positive value")
    x = grid.x_edges
    bounds = x[[0, -1]] if x_interval is None else _coordinates(x_interval, "x_interval")
    if len(bounds) != 2 or not x[0] <= bounds[0] < bounds[1] <= x[-1]:
        raise ValueError("x_interval must have positive length within the grid")
    data = np.asarray(values)
    shape = (grid.z_edges.size - 1, x.size - 1)
    if data.ndim < 2 or data.shape[-2:] != shape:
        raise ValueError(f"Expected trailing shape {shape} for the supplied grid")
    if data.dtype.kind not in "iufc" or not np.isfinite(data).all():
        raise ValueError("Cell values must be finite real or complex densities")

    # The trapezoid is exact when each segment lies within one cell and one response interval.
    edges = grid.z_edges
    breaks = np.union1d(z, edges[(edges > z[0]) & (edges < z[-1])])
    heights = np.interp(breaks, z, w)
    scale = _METRES[grid.length_unit]
    areas = (np.diff(breaks) * scale) * (heights[:-1] * .5 + heights[1:] * .5)
    cells = np.searchsorted(edges, breaks[:-1], side="right") - 1
    dz = np.bincount(cells, weights=areas, minlength=shape[0])
    dx = np.maximum(0., np.minimum(x[1:], bounds[1]) - np.maximum(x[:-1], bounds[0])) * scale
    effective = dz.sum() * dx.sum()
    if not 0 < effective < np.inf:
        raise ValueError("Effective area cannot be represented")
    integral = (data @ dx) @ dz
    mean = integral / effective
    if not np.isfinite(integral).all() or not np.isfinite(mean).all():
        raise ValueError("Readout exceeds numeric range")
    return CellReadout(integral, float(effective), mean)
