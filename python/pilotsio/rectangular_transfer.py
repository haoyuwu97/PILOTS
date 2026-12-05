"""Transfer intensive cell averages between two rectilinear meshes."""

from dataclasses import dataclass

import numpy as np

from .histograms import _name
from .periodic_faces import _edges, _real


@dataclass(frozen=True, eq=False)
class RectangularGrid:
    """Cell boundaries in x and z, expressed in the same named physical unit."""

    x_edges: np.ndarray
    z_edges: np.ndarray
    length_unit: str

    def __post_init__(self):
        if not _name(self.length_unit):
            raise ValueError("Supply the physical length unit for both grid axes")
        for name in ("x_edges", "z_edges"):
            edges = _edges(getattr(self, name), name).copy()
            if not np.isfinite(np.diff(edges)).all():
                raise ValueError("Cell width exceeds float64 range")
            edges.setflags(write=False)
            object.__setattr__(self, name, edges)


def _transfer_axis(values, source, target, axis):
    if source[0] != target[0] or source[-1] != target[-1]:
        raise ValueError("Source and target must cover the same physical rectangle")
    if np.array_equal(source, target):
        return values

    field = np.moveaxis(values, axis, -1)
    output = np.empty((*field.shape[:-1], target.size - 1))
    first = np.searchsorted(source, target[:-1], side="right") - 1
    stop = np.searchsorted(source, target[1:], side="left")
    for j, (begin, end) in enumerate(zip(first, stop)):
        left, right = target[j:j+2]
        lengths = (np.minimum(source[begin+1:end+1], right)
                   - np.maximum(source[begin:end], left))
        fractions = lengths / (right - left)
        output[..., j] = field[..., begin:end] @ fractions
    if not np.isfinite(output).all():
        raise ValueError("Projected field exceeds float64 range")
    return np.moveaxis(output, -1, axis)


def rectangular_cell_averages(values, *, source, target):
    """Area-average a signed or unsigned field over a second mesh.

    The last two axes of values must be source z cells and x cells. Leading
    axes, e.g. species and time, are preserved. The returned intensive field
    has the original physical units. This piecewise-constant representation
    preserves the area integral on the common domain. Geometry is never
    stretched, translated, periodically wrapped or extrapolated.
    """
    if not isinstance(source, RectangularGrid) or not isinstance(target, RectangularGrid):
        raise TypeError("source and target must be RectangularGrid instances")
    if source.length_unit != target.length_unit:
        raise ValueError("Convert source and target edges to the same length unit")
    field = _real(values, "cell averages")
    shape = (source.z_edges.size - 1, source.x_edges.size - 1)
    if field.ndim < 2 or field.shape[-2:] != shape:
        raise ValueError("Final axes must match the source (z, x) cell counts")
    along_x = _transfer_axis(field, source.x_edges, target.x_edges, -1)
    result = _transfer_axis(along_x, source.z_edges, target.z_edges, -2)
    return result.copy() if result is field else result
