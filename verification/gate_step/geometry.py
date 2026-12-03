"""Conservative layer-wise depth mapping for a fixed-area, two-layer device."""
from operator import index
import numpy as np


def map_profile(profile, n, n_film):
    """Map 6 + 6 reference cells (2 nm each) to the n rows of a 24 nm stack.

    profile is a concentration ordered bottom to top, with arbitrary leading
    dimensions. Each layer stretches separately. Each species' inventory
    per area in each layer is preserved, including for nonaligned cell edges.
    """
    if isinstance(n_film, (bool, np.bool_)):
        raise ValueError("n_film must count film rows")
    n, n_film = index(n), index(n_film)
    arr = np.asarray(profile, dtype=float)
    if arr.ndim < 1 or arr.shape[-1] != 12:
        raise ValueError("Expected 12 source depth cells in the last dimension")
    if not np.isfinite(arr).all() or np.any(arr < 0):
        raise ValueError("Concentrations must be finite and nonnegative")
    if not 0 < n_film < n:
        raise ValueError("Both target layers must have at least one row")

    def remap_layer(layer, rows):
        # On a common integer lattice each source cell spans 'rows' units
        # and each target cell spans 6. Its source areal content is 2 * c.
        source_left = np.arange(6)[:, None] * rows
        target_left = np.arange(rows)[None, :] * 6
        overlap = np.maximum(0, np.minimum(source_left + rows, target_left + 6)
                              - np.maximum(source_left, target_left))
        # Each target cell is 24/n nm thick. Multiply the source concentration
        # by the source-cell fraction and the 2/(24/n) thickness ratio.
        weights = (overlap / rows) * (n / 12)
        return layer @ weights

    return np.concatenate((remap_layer(arr[..., :6], n_film),
                           remap_layer(arr[..., 6:], n - n_film)), axis=-1)
