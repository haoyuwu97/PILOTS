"""Compare named cohorts within the same observed trajectory and time strata."""

from collections.abc import Mapping
from numbers import Integral
from typing import NamedTuple

import numpy as np


class CohortWeights(NamedTuple):
    """Rows of support follow strata. Rows of frame_weights follow named cohorts."""

    history_id: str
    cohort_names: tuple
    block_edges: np.ndarray
    support: np.ndarray
    block_weights: np.ndarray
    frame_weights: np.ndarray

    def means(self, observations):
        """Return one weighted mean per cohort, retaining remaining observable axes."""
        values = np.asarray(observations)
        if values.ndim == 0 or values.shape[0] != self.frame_weights.shape[1]:
            raise ValueError("observations must have one row per frame")
        if values.dtype.kind not in "fiu":
            raise ValueError("observations must be real numeric values")
        selected = np.any(self.frame_weights > 0, axis=0)
        if not np.all(np.isfinite(values[selected])):
            raise ValueError("selected observations must be finite")
        if not np.any(selected):
            raise ValueError("no common block meets the minimum support")
        return np.tensordot(self.frame_weights[:, selected], values[selected], axes=(1, 0))


def common_cohort_weights(masks, block_edges, *, history_id, min_count=1):
    """Standardize all cohorts to one empirical time-stratum distribution.

    Supply boolean masks on a common ordered frame axis of one trajectory.
    Increasing integer edges delimit half-open, disjoint strata; frames outside
    the outer edges receive zero weight. A stratum enters only when every cohort
    contributes at least min_count frames. Its mass is proportional to the
    harmonic mean of its cohort counts. Each cohort shares this mass equally
    among its qualifying frames in that stratum. Cohort masks may overlap.

    The weights define a finite-record comparison, with no independence,
    exchangeability, statistical calibration, or fixed physical-time-spacing
    assumption. Zero shared support yields all-zero weights and means() raises.
    """
    if not isinstance(history_id, str) or not history_id or history_id != history_id.strip():
        raise ValueError("history_id must identify one trajectory")
    if not isinstance(masks, Mapping) or len(masks) < 2:
        raise ValueError("supply at least two named cohort masks")
    names = tuple(masks)
    if any(not isinstance(n, str) or not n or n != n.strip() for n in names):
        raise ValueError("cohort names must be nonempty trimmed strings")
    groups = [np.asarray(masks[n]) for n in names]
    if any(g.dtype.kind != "b" or g.ndim != 1 or g.shape != groups[0].shape for g in groups):
        raise ValueError("masks must be boolean vectors on one common frame axis")
    edges = np.asarray(block_edges)
    if (edges.ndim != 1 or len(edges) < 2 or edges.dtype.kind not in "iu"
            or np.any(edges[1:] <= edges[:-1]) or edges[0] < 0 or edges[-1] > len(groups[0])):
        raise ValueError("block_edges must be increasing integer frame boundaries")
    if isinstance(min_count, bool) or not isinstance(min_count, Integral) or min_count < 1:
        raise ValueError("min_count must be a positive integer")
    groups = np.stack(groups)
    boundaries = list(zip(edges[:-1], edges[1:]))
    counts = np.stack([groups[:, lo:hi].sum(axis=1) for lo, hi in boundaries])
    common = np.all(counts >= min_count, axis=1)
    mass = np.zeros(len(boundaries))
    weights = np.zeros(groups.shape)
    if np.any(common):
        mass[common] = 1.0 / np.sum(1.0 / counts[common], axis=1)
        mass /= mass.sum()
        for b in np.flatnonzero(common):
            lo, hi = boundaries[b]
            weights[:, lo:hi] = groups[:, lo:hi] * (mass[b] / counts[b, :, None])
    return CohortWeights(history_id, names, edges.copy(), counts, mass, weights)
