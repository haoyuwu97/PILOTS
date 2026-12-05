"""Linear cell-average readouts of a common periodic field at all translations."""

from dataclasses import dataclass

import numpy as np

from .periodic_faces import _edges, _real
from .periodic_registration import _phase_knots
from .periodic_transfer import periodic_cell_averages


@dataclass(frozen=True, eq=False)
class PeriodicReadouts:
    """Piecewise-affine joint readouts and uniform-phase first and second moments.

    Readouts at an intermediate phase are linear interpolants of the two
    adjacent rows. Both ends represent the same physical registration.
    """

    phase_edges: np.ndarray
    values: np.ndarray
    mean: np.ndarray
    covariance: np.ndarray

    def fraction_in_bounds(self, lower, upper):
        """Fraction of one period satisfying every inclusive readout bound.

        A scalar broadcasts to every readout. Infinite one-sided bounds are
        supported. A plateau exactly on a bound contributes its full length.
        """
        lo, hi = [], []
        for value, result in ((lower, lo), (upper, hi)):
            array = np.asarray(value)
            if array.dtype.kind not in 'iuf' or np.any(np.isnan(array)):
                raise ValueError('Bounds must be real and may not contain NaN')
            if array.ndim > 1 or array.ndim == 1 and array.size != self.mean.size:
                raise ValueError('Supply one bound per readout or a scalar')
            result.extend(np.broadcast_to(array, self.mean.shape))
        lo, hi = np.asarray(lo), np.asarray(hi)
        if np.any(lo > hi):
            raise ValueError('Each lower bound must be at most its upper bound')
        left = self.values[:-1]
        delta = self.values[1:] - left
        moving = delta != 0.
        denominator = np.where(moving, delta, 1.)
        with np.errstate(over='ignore'):
            first = (lo - left) / denominator
            last = (hi - left) / denominator
        start = np.where(moving, np.minimum(first, last), 0.).max(axis=1)
        finish = np.where(moving, np.maximum(first, last), 1.).min(axis=1)
        forbidden = ((~moving) & ((left < lo) | (left > hi))).any(axis=1)
        fractions = np.maximum(0., np.minimum(finish, 1.) - np.maximum(start, 0.))
        fractions[forbidden] = 0.
        return float((np.diff(self.phase_edges)/self.phase_edges[-1]) @ fractions)


def periodic_linear_readouts(values, *, source_edges, target_edges, weights):
    """Translate every feature together around one physical period.

    values has shape (features, source_cells), with real intensive averages.
    weights has shape (readouts, features, target_cells). At target position x
    the source is evaluated at x + phase using periodic wrapping. A readout
    is its specified linear combination of the *target cell averages*.
    Include target cell sizes or normalized aperture fractions in the weights
    when appropriate. Source and target edges use the same length unit.

    The covariance is the population covariance under a uniform translation
    over one full period, evaluated by exact integration of the affine pieces.
    Units follow the supplied weights and fields. No sampling model is fitted.
    """
    source = _edges(source_edges, 'source_edges')
    target = _edges(target_edges, 'target_edges')
    fields = _real(values, 'field averages')
    w = _real(weights, 'readout weights')
    if fields.ndim != 2 or not fields.shape[0] or fields.shape[1] != len(source) - 1:
        raise ValueError('values must have one nonempty feature axis and a source cell axis')
    shape = (fields.shape[0], len(target)-1)
    if w.ndim != 3 or not w.shape[0] or w.shape[1:] != shape:
        raise ValueError(f'weights must have a nonempty readout axis and trailing shape {shape}')

    knots = _phase_knots(source, target)
    readouts = np.empty((len(knots), len(w)))
    for i, phase in enumerate(knots[:-1]):
        averaged = periodic_cell_averages(fields, source_edges=source, target_edges=target, phase=phase)
        readouts[i] = np.einsum('rfx,fx->r', w, averaged)
    readouts[-1] = readouts[0]
    if not np.isfinite(readouts).all():
        raise ValueError('Readouts exceed float64 range')

    # Anchor before centering so constant, large signals have zero covariance.
    centered = readouts - readouts[0]
    lengths = np.diff(knots) / knots[-1]
    midpoint = .5*centered[:-1] + .5*centered[1:]
    offset = lengths @ midpoint
    centered_midpoint = midpoint - offset
    delta = np.diff(centered, axis=0)
    covariance = (centered_midpoint.T*lengths) @ centered_midpoint
    covariance += (delta.T*(lengths/12.)) @ delta
    mean = readouts[0] + offset
    if not np.isfinite(mean).all() or not np.isfinite(covariance).all():
        raise ValueError('Uniform-phase moments exceed float64 range')
    for array in (knots, readouts, mean, covariance):
        array.setflags(write=False)
    return PeriodicReadouts(knots, readouts, mean, covariance)
