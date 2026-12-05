"""Shared phase and reflection of intensive periodic fields measured as cell averages."""
import argparse
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from .periodic_faces import _edges, _real
from .periodic_transfer import periodic_cell_averages


@dataclass(frozen=True)
class PhaseFit:
    """One orientation, a best phase and all closed intervals inside the residual budget."""

    orientation: str
    best_phase: float
    min_rms: float
    feasible_intervals: tuple


def _phase_knots(source, target):
    """Phases where a target cell-average changes its slope."""
    period = float(source[-1] - source[0])
    if not np.isfinite(period) or period <= 0.:
        raise ValueError('Source period must be positive and finite')
    crossings = np.remainder(source[:-1], period)[:, None] - np.remainder(target, period)[None, :]
    return np.unique(np.r_[0., np.remainder(crossings, period).ravel(), period])


def _fit(source, values, target, obs, scale, selected, budget, orientation):
    period = float(source[-1] - source[0])
    if orientation == 'reflected':
        values = values[..., ::-1]
        source = source[0] + (source[-1] - source[::-1])
    knots = _phase_knots(source, target)
    def residual(phase):
        prediction = periodic_cell_averages(values, source_edges=source, target_edges=target, phase=phase)
        r = (prediction[selected] - obs) / scale
        if not np.isfinite(r).all():
            raise ValueError('Scaled registration residual exceeds float64 range')
        return r / np.sqrt(r.size)

    best_phase = 0.
    best_rms = np.inf
    intervals = []
    first = residual(0.)
    left = first
    for lo, hi in zip(knots[:-1], knots[1:]):
        right = first if hi == period else residual(hi)
        delta = right - left
        curvature = float(delta @ delta)
        if not np.isfinite(curvature):
            raise ValueError('Scaled registration curvature exceeds float64 range')
        optimum = np.clip(-(left @ delta) / curvature, 0., 1.) if curvature else 0.
        near = left + optimum * delta
        rms = float(np.linalg.norm(near))
        if not np.isfinite(rms):
            raise ValueError('Scaled registration RMS exceeds float64 range')
        if rms < best_rms:
            best_rms = rms
            best_phase = float((lo + optimum * (hi - lo)) % period)
        if rms <= budget:
            def boundary(end, vector):
                if np.linalg.norm(vector) <= budget:
                    return end
                # At the constrained optimum the slope points outwards on each
                # available side. Stable positive root in distance from that point.
                sign = np.sign(end - optimum)
                margin = (budget - rms) * (budget + rms)
                if margin == 0.:
                    return optimum
                slope = max(0., float(2. * sign * (near @ delta)))
                distance = margin / (.5 * slope + np.hypot(.5 * slope, np.sqrt(curvature * margin)))
                return float(np.clip(optimum + sign * distance, 0., 1.))
            t0, t1 = boundary(0., left), boundary(1., right)
            start = float(lo if t0 == 0 else lo + (hi-lo)*t0)
            stop = float(hi if t1 == 1 else lo + (hi-lo)*t1)
            if intervals and start <= intervals[-1][1]:
                intervals[-1] = (intervals[-1][0], max(intervals[-1][1], stop))
            else:
                intervals.append((start, stop))
        left = right
    return PhaseFit(orientation, best_phase, best_rms, tuple(intervals))


def match_periodic_averages(values, observed, *, source_edges, target_edges,
                           max_rms, scales=1., mask=None):
    """Solve both senses for a *single* translation shared by every feature.

    The final array axis contains signed cell averages; all leading feature
    dimensions must match. Target x samples the source at x+phase. For the
    reflected sense, first reflect the source about its first edge, then
    translate using the same convention. All coordinates share a length unit.

    scales broadcasts over the leading feature dimensions (one positive
    physical reference scale per feature). RMS is the square root of the mean
    squared scaled error over the selected measurements. A boolean mask must
    match observed exactly; NaN or infinite observations are allowed only at
    unselected cells. All source values must be finite. Physical signs, axes
    and registration of different features remain the caller's responsibility.

    Returns two PhaseFit objects in forward/reflected order. Phase intervals
    include their endpoints; 0 and one period denote the same point. All
    disconnected solutions are retained, including a full-period constant
    response or an empty feasible set. Provide an explicit max_rms (including
    floating point tolerance when testing a known match). The residual budget
    has no statistical interpretation unless supplied with one externally.
    """
    source, target = _edges(source_edges, 'source_edges'), _edges(target_edges, 'target_edges')
    period = source[-1] - source[0]
    if not np.isfinite(period) or not np.isfinite(np.diff(target)).all():
        raise ValueError('Grid lengths must be finite')
    values = _real(values, 'source values')
    if values.ndim < 1 or values.shape[-1] != source.size-1:
        raise ValueError('Source values require a final source-cell axis')
    obs = np.asarray(observed)
    if obs.dtype.kind not in 'fiu' or obs.shape != values.shape[:-1]+(target.size-1,):
        raise ValueError('Observed features and target cells must match source features and target grid')
    if mask is None:
        selected = np.ones(obs.shape, dtype=bool)
    else:
        selected = np.asarray(mask)
        if selected.dtype.kind != 'b' or selected.shape != obs.shape:
            raise ValueError('mask must have the boolean observed shape')
    if not np.any(selected):
        raise ValueError('Select at least one observation')
    obs = _real(obs[selected], 'selected observations')
    scales = np.broadcast_to(_real(scales, 'scales'), values.shape[:-1])
    if np.any(scales <= 0):
        raise ValueError('Each feature scale must be positive')
    scale = np.broadcast_to(scales[..., None], selected.shape)[selected]
    budget = _real(max_rms, 'max_rms')
    if budget.ndim != 0 or budget < 0:
        raise ValueError('max_rms must be a nonnegative scalar')
    return tuple(_fit(source, values, target, obs, scale, selected, float(budget), orient)
                 for orient in ('forward', 'reflected'))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path, help='JSON arguments for match_periodic_averages')
    args = parser.parse_args(argv)
    data = json.loads(args.input.read_text(encoding='utf-8'))
    try:
        fits = match_periodic_averages(**data)
    except (ValueError, TypeError) as error:
        parser.error(str(error))
    print(json.dumps([asdict(fit) for fit in fits], allow_nan=False))


if __name__ == '__main__':
    main()
