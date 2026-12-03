"""Conservative transfer of a measured periodic cell-average field."""

import numpy as np

from .periodic_faces import _edges, _real


def periodic_cell_averages(values, *, source_edges, target_edges, phase=0.0):
    """Average a periodic piecewise-constant field over arbitrary target cells.

    ``values[..., i]`` is an intensive signed or unsigned average in source
    cell i. All edges and phase share one physical length unit. Target
    position x samples source position x + phase with periodic wrapping
    about source_edges[0]. Fractions of cells are integrated by length.
    The output replaces the final source-cell axis with the target-cell axis.
    """
    source = _edges(source_edges, 'source_edges')
    target = _edges(target_edges, 'target_edges')
    density = _real(values, 'cell averages')
    shift = _real(phase, 'phase')
    if density.ndim < 1 or density.shape[-1] != source.size - 1:
        raise ValueError('The last axis must contain one average per source cell')
    if shift.ndim != 0:
        raise ValueError('phase must be a scalar in the coordinate length unit')

    local = source - source[0]
    widths = np.diff(target)
    if not np.isfinite(local).all() or not np.isfinite(widths).all() or np.any(np.diff(local) <= 0):
        raise ValueError('Grid lengths must remain finite and resolvable')
    period = local[-1]
    # Reduce coordinates separately so distant periods never need to be tiled.
    starts = (np.remainder(target[:-1], period) - np.remainder(source[0], period)
              + np.remainder(shift, period)) % period
    mean = density @ (np.diff(local) / period)
    output = np.empty((*density.shape[:-1], len(widths)))
    left, right = local[:-1], local[1:]
    for j, (start, width) in enumerate(zip(starts, widths)):
        tail = width % period
        # A source cell can overlap the unwrapped tail once on each side of the seam.
        direct = np.clip(right - start, 0., tail) - np.clip(left - start, 0., tail)
        to_seam = period - start
        wrapped = np.clip(right + to_seam, 0., tail) - np.clip(left + to_seam, 0., tail)
        weights = (direct + wrapped) / width
        output[..., j] = (1. - tail / width) * mean + density @ weights
    if not np.isfinite(output).all():
        raise ValueError('Projected averages exceed float64 range')
    return output
