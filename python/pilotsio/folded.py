"""Contiguous sums of species counts on an explicitly defined folded axis."""

from functools import partial
import math

from .histograms import _common_arrays, _export, _name, _require


def _read(block_size, coordinate, z, mapping, species, bins, frames):
    import numpy as np

    _, array, geom, steps, ids, rows, lo, size = _common_arrays(z, mapping, species, frames)
    _require(mapping.get("fold_coordinate") == coordinate, "fold coordinate mismatch")
    edges = geom("fold_edges_fraction")
    _require(edges.shape == (bins + 1,) and edges[0] == 0 and edges[-1] == 1
             and np.all(np.diff(edges) > 0) and np.allclose(
                 edges, np.linspace(0, 1, bins + 1), rtol=0, atol=1e-14),
             "expected uniform fractional edges from 0 to 1")
    volume = math.prod(size.tolist())
    _require(0 < volume < math.inf, "invalid box volume")
    counts = array("fold_counts", "iu")
    _require(counts.shape == (frames, ids.size, bins) and np.all(counts >= 0),
             "invalid folded counts")
    # All downstream integer sums span at most one block.
    _require(int(counts.max()) * ids.size * bins * block_size <= 2**63 - 1,
             "count overflow risk")
    totals = counts.sum(axis=2, dtype=np.int64)
    _require(np.all(totals == totals[0]), "type inventory changed")
    inventory = np.array([totals[0, r].sum() for r in rows])
    _require(np.all(inventory > 0), "empty selected species")
    blocks = counts.reshape(-1, block_size, ids.size, bins).sum(axis=1, dtype=np.int64)
    selected = np.stack([blocks[:, r, :].sum(axis=1) for r in rows], axis=1)
    _require(np.all(selected.sum(axis=2) == inventory * block_size),
             "lost counts in folded blocks")
    return dict(block_size=block_size, counts=selected.tolist(),
                steps=steps.tolist(), fold_edges_fraction=edges.tolist(),
                fold_coordinate=coordinate, box_lo_A=lo.tolist(), box_L_A=size.tolist(),
                box_volume_A3=volume, inventory=inventory.tolist(),
                species_type_ids={s: mapping["species_type_ids"][s] for s in species})


def export_blocks(archive, prefix, output, *, source_sha256, species, parent_id,
                  model_id, protocol_id, dt_fs, length_unit, fold_coordinate,
                  block_size, expected_frames, expected_bins):
    """Write folded integer counts [block, species, bin]. Return a new JSON Path."""
    _require(_name(fold_coordinate), "declare the expected fold coordinate")
    _require(type(block_size) is int and block_size > 0 and
             type(expected_frames) is int and expected_frames > 0 and
             expected_frames % block_size == 0, "expected whole blocks of frames")
    return _export(archive, prefix, output, source_sha256, species, parent_id, model_id,
                   protocol_id, dt_fs, expected_bins, expected_frames, length_unit,
                   partial(_read, block_size, fold_coordinate), "pilotsio.folded_blocks.v1")
