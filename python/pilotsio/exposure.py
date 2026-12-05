"""Finite rectangular exposures of sampled observables on a common time axis."""

from typing import NamedTuple

import numpy as np


class ExposureResult(NamedTuple):
    """Rows follow input windows. Integrals use observable units times time units."""

    mean: np.ndarray
    integral: np.ndarray
    intervals: np.ndarray
    largest_spacing: np.ndarray


def _real_array(values, name):
    array = np.asarray(values)
    if array.dtype.kind not in "iuf":
        raise ValueError(f"{name} must be real numbers")
    array = np.asarray(array, dtype=np.float64)
    if not np.isfinite(array).all():
        raise ValueError(f"{name} must be finite")
    return array


def average_exposures(times, observations, windows, *, segments=None, max_gap=None):
    """Integrate the piecewise-linear observable over explicit [start, stop] windows.

    The first observation axis indexes times. All other axes, e.g. correlated
    species or channels, use identical integration weights. Times increase
    within a segment. To represent a known instantaneous jump, supply a left
    and a right observation at the same time with different adjacent segment
    labels. Windows may span that jump. An unsampled interval between segments
    is unsupported. A positive max_gap, in the same unit as time, can limit
    the original spacing contributing to any window. No extrapolation is used.
    """
    t = _real_array(times, "times")
    y = _real_array(observations, "observations")
    bounds = _real_array(windows, "windows")
    if t.ndim != 1 or t.size < 2 or y.ndim < 1 or y.shape[0] != len(t):
        raise ValueError("supply at least two times and one observation per time")
    if bounds.ndim != 2 or bounds.shape[1] != 2:
        raise ValueError("windows must have shape (n, 2)")
    if np.any(bounds[:, 0] >= bounds[:, 1]):
        raise ValueError("exposures must have positive duration")
    if np.any(bounds[:, 0] < t[0]) or np.any(bounds[:, 1] > t[-1]):
        raise ValueError("window exceeds the observed range")
    if max_gap is not None:
        gap = _real_array(max_gap, "max_gap")
        if gap.ndim != 0 or gap <= 0:
            raise ValueError("max_gap must be a positive spacing")
    spacing = np.diff(t)
    continuous = np.ones(len(spacing), dtype=bool)
    if segments is not None:
        segment = np.asarray(segments)
        if segment.shape != t.shape or segment.dtype.kind not in "iuUS":
            raise ValueError("provide one integer or text segment label per time")
        continuous = segment[:-1] == segment[1:]
    if np.any(spacing < 0) or np.any((spacing == 0) & continuous):
        raise ValueError("times must be ordered and strictly increase within each segment")

    output_shape = (len(bounds),) + y.shape[1:]
    integral = np.empty(output_shape)
    counts = np.empty(len(bounds), dtype=int)
    largest = np.empty(len(bounds))
    for row, (start, stop) in enumerate(bounds):
        left = t.searchsorted(start, side="right") - 1
        right = t.searchsorted(stop, side="left")
        idx = np.arange(left, right)
        idx = idx[spacing[idx] > 0]
        if not np.all(continuous[idx]):
            raise ValueError(f"window {row} crosses an unsampled segment boundary")
        width = spacing[idx]
        largest[row] = width.max()
        if max_gap is not None and largest[row] > gap:
            raise ValueError(f"window {row} contains spacing greater than max_gap")
        lower = np.maximum(start, t[idx]) - t[idx]
        upper = np.minimum(stop, t[idx + 1]) - t[idx]
        span = upper - lower
        fraction = (lower / width + upper / width) * 0.5
        integral[row] = (np.tensordot(span * (1 - fraction), y[idx], axes=1)
                         + np.tensordot(span * fraction, y[idx + 1], axes=1))
        counts[row] = len(idx)
    duration = (bounds[:, 1] - bounds[:, 0]).reshape((-1,) + (1,) * (y.ndim - 1))
    return ExposureResult(integral / duration, integral, counts, largest)
