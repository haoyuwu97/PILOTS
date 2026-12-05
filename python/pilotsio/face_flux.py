"""Integrate oriented face densities on a two-dimensional rectilinear grid."""
import operator

import numpy as np

from .rectangular_transfer import RectangularGrid

_METRES = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6,
           "nm": 1e-9, "angstrom": 1e-10}


def integrate_face_flux(values, *, grid, axis, face_index, normal, interval=None):
    """Integrate face-averaged density over an oriented, mesh-aligned plane.

    For axis="x", values end in (nz, nx+1); for "z", in (nz+1, nx).
    Components point in the direction of increasing coordinates. normal is
    +1 or -1 relative to that direction. interval contains the physical
    endpoints along the plane, in the grid length unit; default is full span.
    Each face cell is piecewise constant along the segment. The output is
    the signed density multiplied by metres, retaining all leading axes,
    including independent species, time samples or complex phasors.
    """
    if not isinstance(grid, RectangularGrid):
        raise TypeError("grid must be a RectangularGrid")
    if grid.length_unit not in _METRES:
        raise ValueError("Supported length units are m, cm, mm, um, nm and angstrom")
    if axis not in ("x", "z"):
        raise ValueError("axis must be x or z")
    direction = np.asarray(normal)
    if direction.ndim != 0 or direction.dtype.kind not in "iuf" or normal not in (-1, 1):
        raise ValueError("normal must be +1 or -1")
    if isinstance(face_index, (bool, np.bool_)):
        raise ValueError("face_index must be an integer plane index")
    try:
        face = operator.index(face_index)
    except TypeError as exc:
        raise ValueError("face_index must be an integer plane index") from exc
    nz, nx = len(grid.z_edges) - 1, len(grid.x_edges) - 1
    shape = (nz, nx+1) if axis == "x" else (nz+1, nx)
    data = np.asarray(values)
    if data.ndim < 2 or data.shape[-2:] != shape:
        raise ValueError(f"Expected trailing shape {shape} for {axis}-face data")
    if data.dtype.kind not in "iufc" or not np.all(np.isfinite(data)):
        raise ValueError("Face densities must be finite real or complex numbers")
    if face < 0 or face > (nx if axis == "x" else nz):
        raise ValueError("face_index is outside the supplied grid")
    edges = grid.z_edges if axis == "x" else grid.x_edges
    if interval is None:
        low, high = edges[0], edges[-1]
    else:
        bounds = np.asarray(interval)
        if bounds.shape != (2,) or bounds.dtype.kind not in "iuf" or not np.all(np.isfinite(bounds)):
            raise ValueError("interval requires two finite physical coordinates")
        low, high = bounds
        if not edges[0] <= low < high <= edges[-1]:
            raise ValueError("interval must have positive length within the grid")
    widths = np.maximum(0., np.minimum(edges[1:], high) - np.maximum(edges[:-1], low))
    line = data[..., :, face] if axis == "x" else data[..., face, :]
    result = line @ (float(normal) * _METRES[grid.length_unit] * widths)
    if not np.all(np.isfinite(result)):
        raise ValueError("Integrated flux exceeds numeric range")
    return result
