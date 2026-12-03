"""Reduce overlapping observed-frame selections in one pass over a parent stream."""

import re

import numpy as np

from .sampling import _check_indices, _digest, _indices, _integer


def _plan(selection, parent_id, source_sha256):
    if not isinstance(selection, dict) or selection.get("schema") != "pilotsio.frame_selection.v1":
        raise ValueError("expected a pilotsio.frame_selection.v1 receipt")
    if selection.get("parent_id") != parent_id or selection.get("source_sha256") != source_sha256:
        raise ValueError("frame selection belongs to another parent or source")
    start = _integer(selection.get("window_start"), "window_start")
    stop = _integer(selection.get("window_stop"), "window_stop")
    budget = _integer(selection.get("budget"), "budget")
    strategy = selection.get("strategy")
    if start < 0 or not 1 <= budget <= stop - start or strategy not in ("recent", "spaced", "explicit"):
        raise ValueError("invalid selection window, budget or strategy")
    if not all(isinstance(selection.get(name), (tuple, list)) and len(selection[name]) == budget
               for name in ("frame_indices", "step_ids")):
        raise ValueError("selection requires one index and timestep per budgeted observation")
    indices = [_integer(v, "frame index") for v in selection["frame_indices"]]
    steps = [_integer(v, "step") for v in selection["step_ids"]]
    _check_indices(indices, start, stop)
    if strategy != "explicit" and indices != _indices(start, stop, budget, strategy):
        raise ValueError("receipt indices disagree with the acquisition policy")
    if any(b <= a for a, b in zip(steps, steps[1:])):
        raise ValueError("receipt timesteps must increase strictly")
    identity = dict(parent_id=parent_id, source_sha256=source_sha256,
                    frame_indices=indices, step_ids=steps)
    if _digest(identity) != selection.get("selection_sha256"):
        raise ValueError("selection digest mismatch")
    return indices, steps


def mean_selected_frames(frames, selections, *, parent_id, source_sha256):
    """Return equally weighted means in selection order, preserving all observable axes.

    frames yields (integer timestep, scalar or array) starting at source index zero.
    selections contains receipts from select_frames or select_frame_indices for this parent.
    Each visited timestep is checked, and a shared frame contributes to all its
    selections in the same pass. Iteration ends at the last selected observation.
    The caller authenticates source bytes and supplies common observable units.
    """
    if not isinstance(parent_id, str) or not parent_id or parent_id.strip() != parent_id:
        raise ValueError("expected a nonempty trimmed parent ID")
    if not isinstance(source_sha256, str) or not re.fullmatch(r"[0-9a-f]{64}", source_sha256):
        raise ValueError("expected a lowercase SHA-256 source digest")

    visits = {}
    sizes = []
    for row, selection in enumerate(selections):
        indices, steps = _plan(selection, parent_id, source_sha256)
        sizes.append(len(indices))
        for index, step in zip(indices, steps):
            expected, recipients = visits.setdefault(index, (step, []))
            if step != expected:
                raise ValueError(f"selections disagree on timestep at index {index}")
            recipients.append(row)
    if not sizes:
        raise ValueError("at least one selection is required")

    means = None
    previous = None
    for index, (step, values) in enumerate(frames):
        step = _integer(step, "stream timestep")
        if previous is not None and step <= previous:
            raise ValueError(f"stream timesteps must increase strictly at index {index}")
        previous = step
        requested = visits.pop(index, None)
        if requested is None:
            continue
        expected, recipients = requested
        if step != expected:
            raise ValueError(f"expected timestep {expected} at index {index}, found {step}")
        values = np.asarray(values)
        if values.dtype.kind not in "fiu" or values.size == 0:
            raise ValueError("selected values must be nonempty real numeric arrays")
        values = values.astype(np.float64, copy=False)
        if not np.isfinite(values).all():
            raise ValueError("selected values must be finite in float64")
        if means is None:
            means = np.zeros((len(sizes),) + values.shape, dtype=np.float64)
        if values.shape != means.shape[1:]:
            raise ValueError(f"observable shape changed at index {index}")
        for row in recipients:
            means[row] += values / sizes[row]
        if not visits:
            if not np.isfinite(means).all():
                raise ValueError("selected means exceed float64 range")
            return means
    raise ValueError(f"source ended before selected frame {min(visits)}")
