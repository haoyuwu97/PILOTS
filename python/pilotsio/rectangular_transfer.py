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


def _nested_blocks(edges, partitions):
    indices = np.searchsorted(edges, partitions)
    if (indices[0] != 0 or indices[-1] != len(edges) - 1 or
            not np.array_equal(edges[indices], partitions)):
        raise ValueError("Block edges must be source edges and span the same domain")
    blocks = []
    for first, last in zip(indices[:-1], indices[1:]):
        local = edges[first:last + 1]
        widths = np.diff(local)
        span = local[-1] - local[0]
        if not np.isfinite(span):
            raise ValueError("Block width exceeds float64 range")
        weights = widths / span
        centers = (local[:-1] - local[0]) / span + 0.5 * weights
        centers -= weights @ centers
        variance = weights @ (centers * centers)
        if len(widths) > 1 and (not np.all(weights > 0) or variance <= 0):
            raise ValueError("Subcell moments are unresolved on the supplied block")
        dual = weights * centers / variance if variance > 0 else np.zeros_like(centers)
        blocks.append((slice(first, last), weights, centers, dual))
    return blocks


def rectangular_affine_projection(values, *, grid, blocks):
    """Project signed densities onto a local affine basis on nested rectangles.

    Results are cell averages on the original grid. Each block preserves the
    integral of the field and its first x and z moments, computed at the source
    cell centers. Leading axes (e.g. species or frame) remain independent.
    One-cell directions have no resolved slope. The fit uses cell area as its
    weight and does not preserve positivity, extrema or higher moments.
    Include physical interfaces among block edges to avoid smoothing across them.
    """
    if not isinstance(grid, RectangularGrid) or not isinstance(blocks, RectangularGrid):
        raise TypeError("grid and blocks must be RectangularGrid instances")
    if grid.length_unit != blocks.length_unit:
        raise ValueError("Convert grid and block edges to the same length unit")
    field = _real(values, "signed cell averages")
    shape = (grid.z_edges.size - 1, grid.x_edges.size - 1)
    if field.ndim < 2 or field.shape[-2:] != shape:
        raise ValueError("Final axes must match the source (z, x) cell counts")
    x_blocks = _nested_blocks(grid.x_edges, blocks.x_edges)
    z_blocks = _nested_blocks(grid.z_edges, blocks.z_edges)
    output = np.empty_like(field)
    for iz, wz, z, dz in z_blocks:
        for ix, wx, x, dx in x_blocks:
            patch = field[..., iz, ix]
            depth_means = patch @ wx
            mean = depth_means @ wz
            x_slope = (patch @ dx) @ wz
            z_slope = depth_means @ dz
            output[..., iz, ix] = (mean[..., None, None]
                                   + x_slope[..., None, None] * x
                                   + z_slope[..., None, None] * z[:, None])
    if not np.isfinite(output).all():
        raise ValueError("Affine approximation exceeds float64 range")
    return output
