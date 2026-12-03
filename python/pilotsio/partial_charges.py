"""Signed per-site or cell-integrated charge on the two faces of a periodic sample."""

from math import fsum
from typing import NamedTuple

import numpy as np

from .periodic_faces import _edges, _radial_grid, _real, _split_integrals


class FaceCharges(NamedTuple):
    """Cell integrals in elementary-charge units, each face ordered outwards."""

    negative: np.ndarray
    positive: np.ndarray


def bin_periodic_site_charges(positions, partial_charge_e, *, period_edges, center,
                              radial_edges):
    """Bin one group's point charges exactly, using one periodic depth coordinate.

    Inputs for one frame are parallel vectors. Positions, the box endpoints,
    center and radial edges use the same length unit. Sites at the center count
    toward the positive side. Its antipode counts toward the negative side.
    Interior radial edges belong to the outward cell. Empty groups are valid.
    """
    positions = _real(positions, "positions")
    charges = _real(partial_charge_e, "partial_charge_e")
    bounds = _edges(period_edges, "period_edges")
    center = _real(center, "center")
    if positions.ndim != 1 or charges.shape != positions.shape:
        raise ValueError("supply one signed partial charge per site position")
    if bounds.size != 2 or center.ndim != 0:
        raise ValueError("supply the two endpoints of one period and a scalar center")
    length = bounds[1] - bounds[0]
    radial = _radial_grid(radial_edges, length)
    with np.errstate(over="ignore", invalid="ignore"):
        displacement = np.fmod(positions - center, length)
    if not np.isfinite(displacement).all():
        raise ValueError("relative site coordinates exceed the floating-point range")
    half = radial[-1]
    displacement[displacement >= half] -= length
    displacement[displacement < -half] += length
    cells = len(radial) - 1
    indices = np.searchsorted(radial, np.abs(displacement), side="right") - 1
    # Include the antipode in the final radial cell.
    indices = np.minimum(indices, cells - 1) + (displacement >= 0) * cells
    order = np.argsort(indices, kind="stable")
    edges = np.searchsorted(indices[order], np.arange(2 * cells + 1))
    ordered_charges = charges[order]
    try:
        sums = np.array([fsum(ordered_charges[a:b]) for a, b in zip(edges[:-1], edges[1:])])
    except OverflowError as exc:
        raise ValueError("integrated charge exceeds float64 range") from exc
    return FaceCharges(sums[:cells], sums[cells:])


def _signed_bin_sums(contributions, offsets, *, axis):
    # Accumulate opposite charges accurately even if their net is much smaller
    # than either sign. The projection always stores cells on the last axis.
    rows = contributions.reshape((-1, contributions.shape[-1]))
    ends = np.r_[offsets[1:], contributions.shape[-1]]
    sums = np.empty((len(rows), len(offsets)))
    try:
        for i, row in enumerate(rows):
            sums[i] = [fsum(row[a:b]) for a, b in zip(offsets, ends)]
    except OverflowError as exc:
        raise ValueError("projected charge exceeds float64 range") from exc
    return sums.reshape((*contributions.shape[:-1], len(offsets)))


def split_periodic_charge(charge_e, *, cell_edges, center, radial_edges):
    """Conservatively project signed cell-integrated charge, uniform within a source cell.

    The last axis holds charge in units of the elementary charge. Leading axes
    can hold families sharing the same grid, center and period. Apply this to
    integrated charge only. For individual site data, use bin_periodic_site_charges.
    """
    charge = _real(charge_e, "charge_e")
    return FaceCharges(*_split_integrals(charge, cell_edges, center, radial_edges,
                                         reducer=_signed_bin_sums))


def charge_to_coulomb_m3(charge_e, *, area_nm2, device_edges_nm):
    """Convert each signed cell integral to its device-volume average in C/m³.

    Supply one physical cross-sectional area and one target depth width per
    cell. No compensating charge, symmetry or dielectric screening is imposed.
    """
    charge = _real(charge_e, "charge_e")
    area = _real(area_nm2, "area_nm2")
    edges = _edges(device_edges_nm, "device_edges_nm")
    if area.ndim != 0 or area <= 0:
        raise ValueError("area_nm2 must be a positive scalar")
    if charge.ndim < 1 or charge.shape[-1] != len(edges) - 1:
        raise ValueError("supply one signed charge for each device cell")
    widths = np.diff(edges)
    if not np.isfinite(widths).all():
        raise ValueError("device widths exceed the floating-point range")
    # One elementary charge per nm³ equals 1.602176634e8 C/m³.
    density = (charge / area) * 1.602176634e8 / widths
    if not np.isfinite(density).all():
        raise ValueError("charge density exceeds float64 range")
    return density
