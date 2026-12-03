"""Resolve the two sides of a plane in a periodic one-dimensional histogram."""

from typing import NamedTuple

import numpy as np


class FaceCounts(NamedTuple):
    """Cell integrals on the negative and positive sides, both directed outwards."""

    negative: np.ndarray
    positive: np.ndarray


def _real(values, name):
    data = np.asarray(values)
    if data.dtype.kind not in "fiu" or not np.isfinite(data).all():
        raise ValueError(f"{name} requires finite real numbers")
    data = data.astype(float, copy=False)
    if not np.isfinite(data).all():
        raise ValueError(f"{name} exceeds float64 range")
    return data


def _edges(values, name):
    data = _real(values, name)
    if data.ndim != 1 or data.size < 2 or not np.all(np.diff(data) > 0):
        raise ValueError(f"{name} needs at least two strictly increasing edges")
    return data


def _project(counts, source, target, reducer):
    # In translated coordinates, target covers at most half of two tiled boxes.
    # Integrate local overlaps directly; subtracting large cumulative counts
    # can erase a lightly occupied region following a densely occupied one.
    interior = source[(source > target[0]) & (source < target[-1])]
    edges = np.union1d(target, interior)
    source_cell = np.searchsorted(source, edges[:-1], side="right") - 1
    target_cell = np.searchsorted(target, edges[:-1], side="right") - 1
    fraction = np.diff(edges) / np.diff(source)[source_cell]
    contributions = counts[..., source_cell % counts.shape[-1]] * fraction
    offsets = np.r_[0, 1 + np.flatnonzero(np.diff(target_cell))]
    return reducer(contributions, offsets, axis=-1)


def split_periodic_counts(counts, *, cell_edges, center, radial_edges):
    """Integrate cell counts onto outward distance bins on either side of center.

    The last axis of counts holds cell integrals, uniform within each source
    cell. Earlier axes (e.g. species) are preserved. All coordinates use one
    length unit. The source edges span exactly one period and radial edges must
    span zero to half that period. The center can be outside the original box.
    No symmetry or electroneutrality is imposed. All-zero species are valid.
    """
    counts = _real(counts, "counts")
    if np.any(counts < 0):
        raise ValueError("counts must be nonnegative")
    return FaceCounts(*_split_integrals(counts, cell_edges, center, radial_edges))


def _radial_grid(radial_edges, length):
    radial = _edges(radial_edges, "radial_edges")
    if (not np.isfinite(length) or length <= 0 or radial[0] != 0 or
            not np.isclose(radial[-1], length/2, atol=0, rtol=8*np.finfo(float).eps)):
        raise ValueError("radial_edges must run from zero to half the period")
    radial = radial.copy()
    radial[-1] = length/2
    if not np.all(np.diff(radial) > 0):
        raise ValueError("radial grid loses distinct edges at the half-period")
    return radial


def _split_integrals(values, cell_edges, center, radial_edges, reducer=np.add.reduceat):
    edges = _edges(cell_edges, "cell_edges")
    center = _real(center, "center")
    if values.ndim < 1 or values.shape[-1] != len(edges)-1:
        raise ValueError("supply one integrated value for each source cell")
    if center.ndim != 0:
        raise ValueError("center must be scalar")
    local = edges - edges[0]
    length = local[-1]
    if not np.isfinite(length) or not np.all(np.diff(local) > 0):
        raise ValueError("source cells are not resolvable in relative coordinates")
    radial = _radial_grid(radial_edges, length)
    offset = (center - edges[0]) % length
    tiled = np.r_[local, length + local[1:]]
    # Keep each half inside [0, 2*period] while traversing in increasing z.
    positive = offset + radial
    negative = offset - radial[::-1] + (length if offset < length/2 else 0.)
    for grid in (tiled, negative, positive):
        if not np.isfinite(grid).all() or not np.all(np.diff(grid) > 0):
            raise ValueError("coordinate transformation loses distinct cell edges")
    a = _project(values, tiled, negative, reducer)[..., ::-1]
    b = _project(values, tiled, positive, reducer)
    if not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError("projected integrals exceed float64 range")
    return a, b


def counts_to_mol_m3(counts, *, area_nm2, device_edges_nm):
    """Convert counts for ONE sampled cross-section into device cell averages.

    Coordinate stretching preserves particles per unit area interval by
    interval. An area for each group of equivalent interfaces, if used, must
    be selected explicitly by the caller.
    """
    counts = _real(counts, "counts")
    area = _real(area_nm2, "area_nm2")
    edges = _edges(device_edges_nm, "device_edges_nm")
    if area.ndim != 0 or area <= 0:
        raise ValueError("area_nm2 must be a positive scalar")
    if counts.ndim < 1 or counts.shape[-1] != len(edges)-1 or np.any(counts < 0):
        raise ValueError("one nonnegative count is required for each target cell")
    # 1 nm^3 = 1e-27 m^3. Avogadro's constant is exact in SI.
    concentration = (counts / area) * (1.e27 / 6.02214076e23) / np.diff(edges)
    if not np.isfinite(concentration).all():
        raise ValueError("cell concentration exceeds float64 range")
    return concentration
