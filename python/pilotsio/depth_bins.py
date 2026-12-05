"""Inventory and optional centroid measurements from cell-average depth profiles."""

from dataclasses import dataclass
import operator
from typing import NamedTuple

import numpy as np

from .periodic_faces import _edges


class CountBounds(NamedTuple):
    """Sharp minimum and maximum site counts, preserving leading input axes."""

    minimum: object
    maximum: object


def count_window_bounds(counts, *, cell_edges_nm, window_nm):
    """Bound site counts in a physical window from integer depth histograms.

    The last axis is the source depth grid. Frame and species axes, when
    supplied, remain separate. Source and window edges use the same nm axis
    and left-closed/right-open convention, including the domain's terminal
    edge if it was included by the source histogram. A bin touching a window
    at only one edge contributes no sites from outside. No distribution of
    the sites within a partially occupied bin is assumed.

    Each endpoint is attainable for this window. Different windows on the
    same histogram share particles, so their endpoints need not be jointly
    attainable. Python-integer sums preserve large unsigned inventories.
    """
    edges = _edges(cell_edges_nm, "cell_edges_nm")
    window = _edges(window_nm, "window_nm")
    if len(window) != 2 or window[0] < edges[0] or window[1] > edges[-1]:
        raise ValueError("window_nm must contain two ends inside the histogram")
    hist = np.asarray(counts)
    if (hist.ndim < 1 or hist.shape[-1] != len(edges) - 1
            or hist.dtype.kind not in "iu" or (hist < 0).any()):
        raise ValueError("supply nonnegative integer site counts on the final axis")
    low, high = window
    whole = (edges[:-1] >= low) & (edges[1:] <= high)
    possible = (edges[:-1] < high) & (edges[1:] > low)
    return CountBounds(hist[..., whole].sum(axis=-1, dtype=object),
                       hist[..., possible].sum(axis=-1, dtype=object))


@dataclass(frozen=True)
class DepthObservation:
    """One species on a common depth axis. Centroids are local to each group in nm."""

    cell_edges_nm: tuple
    cut_indices: tuple
    areal_mol_m2: tuple
    centroid_nm: tuple = None


def _geometry(edges, cuts):
    edges = np.asarray(edges)
    if edges.ndim != 1 or len(edges) < 2 or edges.dtype.kind not in 'iuf':
        raise ValueError('cell_edges_nm must contain at least two real edges')
    edges = edges.astype(float)
    widths = np.diff(edges)
    if not np.isfinite(edges).all() or not np.isfinite(widths).all() or (widths <= 0).any():
        raise ValueError('cell_edges_nm must be finite and strictly increasing')
    cuts = tuple(cuts)
    if any(isinstance(v, (bool, np.bool_)) for v in cuts):
        raise ValueError('cut_indices must be integer edge indices')
    try:
        cuts = tuple(operator.index(v) for v in cuts)
    except TypeError as exc:
        raise ValueError('cut_indices must be integer edge indices') from exc
    if (len(cuts) < 2 or cuts[0] != 0 or cuts[-1] != len(widths)
            or any(b <= a for a,b in zip(cuts, cuts[1:]))):
        raise ValueError('cut_indices must partition every cell exactly once')
    return edges, widths, cuts


def _centers(edges):
    local = edges - edges[0]
    centers = local[:-1] + np.diff(edges) / 2
    if not np.isfinite(centers).all() or np.any(np.diff(centers) <= 0):
        raise ValueError('local cell centers are not representable')
    return centers


def observe(concentration_mol_m3, *, cell_edges_nm, cut_indices, with_centroid=False):
    """Integrate a piecewise constant concentration over user-specified groups."""
    if type(with_centroid) is not bool:
        raise ValueError('with_centroid must be boolean')
    edges, widths, cuts = _geometry(cell_edges_nm, cut_indices)
    c = np.asarray(concentration_mol_m3)
    if (c.shape != widths.shape or c.dtype.kind not in 'iuf'
            or not np.isfinite(c).all() or (c < 0).any()):
        raise ValueError('supply one finite, nonnegative concentration per cell')
    cell_amount = c * (widths * 1.e-9)
    amounts, centroids = [], []
    for a,b in zip(cuts, cuts[1:]):
        amount = float(cell_amount[a:b].sum())
        if not np.isfinite(amount):
            raise ValueError('group amount outside float range')
        amounts.append(amount)
        if with_centroid:
            if amount:
                x = _centers(edges[a:b+1])
                weights = cell_amount[a:b] / amount
                distance = float(weights @ (x-x[0]))
                mid = (x[-1] - x[0]) / 2
                depth = x[0]+distance if distance <= mid else x[-1]-weights @ (x[-1]-x)
                centroids.append(float(depth))
            else:
                centroids.append(None)
    return DepthObservation(tuple(map(float, edges)), cuts, tuple(amounts),
                            tuple(centroids) if with_centroid else None)


def _probabilities(widths, x, depth):
    if not np.isscalar(depth) or np.asarray(depth).dtype.kind not in 'iuf':
        raise ValueError('occupied group needs a finite numeric centroid')
    if not x[0] <= depth <= x[-1]:
        raise ValueError('centroid outside the sampled cell centers')
    if depth in (x[0], x[-1]):
        w = np.zeros(len(x))
        w[0 if depth == x[0] else -1] = 1.
        return w
    span = x[-1] - x[0]
    positions = (x - x[0]) / span
    target = (depth - x[0]) / span
    prior = widths / widths.sum()
    if target > prior @ positions:
        positions = (x[-1] - x) / span
        target = (x[-1] - depth) / span
    # The mean falls monotonically as beta increases. Cell widths give the
    # reference measure for a spatially uniform concentration on unequal cells.
    log_prior = np.log(widths)
    def weights(beta):
        log_w = log_prior - beta * positions
        w = np.exp(log_w - max(log_w))
        return w / w.sum()
    left,right = 0.,1.
    while weights(right) @ positions > target:
        right *= 2
    for _ in range(100):
        beta = (left+right)/2
        w = weights(beta)
        mean = w @ positions
        if mean == target or beta in (left,right):
            break
        if mean > target:
            left = beta
        else:
            right = beta
    return w


def reconstruct(observation):
    """Return mol/m³ cell averages consistent with the supplied depth labels.

    Amount alone gives uniform concentration within each group. A centroid
    adds the maximum relative entropy constraint on that group's cell masses.
    """
    edges,widths,cuts = _geometry(observation.cell_edges_nm, observation.cut_indices)
    amounts = np.asarray(observation.areal_mol_m2)
    centroids = observation.centroid_nm
    if (amounts.shape != (len(cuts)-1,) or amounts.dtype.kind not in 'iuf'
            or not np.isfinite(amounts).all() or (amounts < 0).any()):
        raise ValueError('supply one finite nonnegative areal amount per group')
    if centroids is not None and len(centroids) != len(amounts):
        raise ValueError('centroid count does not match the groups')
    out = np.zeros(len(widths))
    for i,(a,b) in enumerate(zip(cuts, cuts[1:])):
        size = widths[a:b]
        if amounts[i] == 0:
            if centroids is not None and centroids[i] is not None:
                raise ValueError('empty group requires centroid None')
        elif centroids is None:
            out[a:b] = amounts[i] / (size.sum() * 1.e-9)
        else:
            w = _probabilities(size, _centers(edges[a:b+1]), centroids[i])
            out[a:b] = amounts[i] * w / (size * 1.e-9)
    if not np.isfinite(out).all():
        raise ValueError('reconstructed concentration outside float range')
    return out
