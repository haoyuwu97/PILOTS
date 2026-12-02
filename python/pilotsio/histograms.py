"""Export whole-bin species counts from a declared fixed-box histogram archive."""

import hashlib
import io
import json
import math
from pathlib import Path
import re
import zipfile


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _name(value):
    return isinstance(value, str) and bool(value.strip()) and value == value.strip()


def _object(pairs):
    obj = dict(pairs)
    _require(len(obj) == len(pairs), "duplicate JSON key")
    return obj


def _members(z):
    members = set(z.namelist())
    _require(len(members) == len(z.infolist()), "duplicate archive member")
    return members


def _rows(mapping, type_ids, species):
    _require(isinstance(mapping, dict), "expected a mapping object")
    if "length_unit" in mapping:
        _require(mapping["length_unit"] == "angstrom", "conflicting length unit")
    groups = mapping.get("species_type_ids")
    _require(isinstance(groups, dict) and groups, "missing species_type_ids")
    inverse = {}
    for label, ids in groups.items():
        _require(_name(label) and isinstance(ids, list) and ids, "invalid type group")
        for value in ids:
            _require(type(value) is int and value > 0, "invalid type ID")
            _require(value not in inverse, "duplicate type in mapping")
            inverse[value] = label
    _require(set(inverse) == set(type_ids), "type_ids and mapping disagree")
    if "type_species" in mapping:
        _require(mapping["type_species"] == {str(k): v for k, v in inverse.items()},
                 "inconsistent inverse mapping")
    _require(set(species) <= groups.keys(), "unknown requested species")
    index = {value: i for i, value in enumerate(type_ids)}
    return [[index[value] for value in groups[s]] for s in species]


def _common_arrays(z, mapping, species, frames):
    import numpy as np

    names = _members(z)
    _require(all(n.endswith(".npy") for n in names), "invalid NPZ member")
    def array(key, kinds):
        name = key + ".npy"
        _require(name in names, "missing array " + key)
        with z.open(name) as f:
            a = np.lib.format.read_array(f, allow_pickle=False)
        _require(a.dtype.kind in kinds and a.dtype.itemsize <= 8, "invalid dtype: " + key)
        return a

    steps = array("steps", "iu")
    _require(steps.shape == (frames,) and steps[0] >= 0 and
             np.all(steps[1:] > steps[:-1]), "invalid or unordered steps")
    ids = array("type_ids", "iu")
    _require(ids.ndim == 1 and ids.size and np.unique(ids).size == ids.size,
             "invalid or repeated type_ids")
    rows = _rows(mapping, ids.tolist(), species)

    def geometry(key):
        a = array(key, "fiu")
        if a.dtype.kind in "iu":
            _require(int(a.max()) <= 2**53 and int(a.min()) >= -2**53,
                     "geometry exceeds exact integer range")
        _require(np.isfinite(a).all(), "nonfinite geometry: " + key)
        return a.astype(np.float64)

    def box(key):
        a = geometry(key)
        _require(a.shape == (frames, 3) and np.all(a == a[0]), "invalid or changing " + key)
        return a[0]

    lo, size = box("box_lo"), box("box_L")
    _require(np.all(size > 0) and np.isfinite(lo + size).all() and
             np.all(lo + size > lo), "invalid box dimensions")
    return names, array, geometry, steps, ids, rows, lo, size


def _read(z, mapping, species, cells, frames):
    import numpy as np

    names, array, geometry, steps, ids, rows, lo, size = _common_arrays(z, mapping, species, frames)
    for stem in ("raw_counts_", "raw_z_edges_"):
        _require({n for n in names if n.startswith(stem)} ==
                 {f"{stem}{i}.npy" for i in range(frames)}, "wrong frame keys: " + stem)

    edges = geometry("raw_z_edges_0")
    _require(edges.ndim == 1 and edges.size > cells and
             np.all(edges[1:] > edges[:-1]) and
             edges[0] == lo[2] and edges[-1] == lo[2] + size[2],
             "invalid absolute z edges or too many cells")
    cuts = np.rint(np.linspace(0, edges.size - 1, cells + 1)).astype(int)
    _require(np.all(cuts[1:] > cuts[:-1]), "empty bin group")

    counts = []
    for i in range(frames):
        if i:
            _require(np.array_equal(edges, geometry(f"raw_z_edges_{i}")),
                     f"z edges changed at frame {i}")
        raw = array(f"raw_counts_{i}", "iu")
        _require(raw.shape == (ids.size, edges.size - 1) and np.all(raw >= 0),
                 f"invalid counts at frame {i}")
        # Bound every subsequent nonnegative int64 sum before any conversion.
        _require(int(raw.max()) * raw.size <= 2**63 - 1, "count overflow risk")
        totals = raw.sum(axis=1, dtype=np.int64)
        if i == 0:
            inventory = totals
            _require(all(inventory[r].sum() > 0 for r in rows), "empty selected species")
        _require(np.array_equal(inventory, totals), f"type inventory changed at frame {i}")
        selected = np.stack([raw[r].sum(axis=0, dtype=np.int64) for r in rows])
        counts.append(np.add.reduceat(selected, cuts[:-1], axis=1).tolist())

    return dict(counts=counts, steps=steps.tolist(), edges_A=edges[cuts].tolist(),
                raw_edge_indices=cuts.tolist(), box_lo_A=lo.tolist(), box_L_A=size.tolist(),
                species_type_ids={s: mapping["species_type_ids"][s] for s in species})


def export_counts(archive, prefix, output, *, source_sha256, species, parent_id,
                  model_id, protocol_id, dt_fs, cells, expected_frames, length_unit):
    """Write a new JSON file and return its Path. Clock, units and IDs are caller declarations."""
    return _export(archive, prefix, output, source_sha256, species, parent_id,
                   model_id, protocol_id, dt_fs, cells, expected_frames, length_unit,
                   _read, "pilotsio.raw_z_counts.v1")


def _export(archive, prefix, output, source_sha256, species, parent_id, model_id,
            protocol_id, dt_fs, cells, expected_frames, length_unit, read, schema):
    _require(_name(prefix) and "\\" not in prefix and
             all(p not in ("", ".", "..") for p in prefix.split("/")), "invalid prefix")
    _require(all(_name(s) for s in (parent_id, model_id, protocol_id)), "missing identity")
    _require(isinstance(species, (tuple, list)) and species and
             all(_name(s) for s in species) and len(set(species)) == len(species),
             "expected an ordered list of unique species")
    _require(length_unit == "angstrom", "expected length_unit='angstrom'")
    _require(type(dt_fs) in (int, float) and math.isfinite(dt_fs) and dt_fs > 0,
             "dt_fs must be finite and positive")
    _require(all(type(n) is int and n > 0 for n in (cells, expected_frames)),
             "cells and expected_frames must be positive integers")
    _require(isinstance(source_sha256, str) and re.fullmatch("[0-9a-f]{64}", source_sha256),
             "expected lowercase SHA-256")

    dest = Path(output)
    if dest.exists():
        raise FileExistsError(dest)
    mapping_name = prefix + "/histogram_mapping.json"
    data_name = prefix + "/per_frame_z_histograms.npz"
    with open(archive, "rb") as src:
        digest = hashlib.sha256()
        for chunk in iter(lambda: src.read(1 << 20), b""):
            digest.update(chunk)
        _require(digest.hexdigest() == source_sha256, "source SHA-256 mismatch")
        src.seek(0)
        with zipfile.ZipFile(src) as outer:
            _require({mapping_name, data_name} <= _members(outer), "missing histogram member")
            mapping = json.loads(outer.read(mapping_name).decode("utf-8"), object_pairs_hook=_object)
            with zipfile.ZipFile(io.BytesIO(outer.read(data_name))) as z:
                obj = read(z, mapping, species, cells, expected_frames)

    obj.update(schema=schema, species=list(species),
               parent_id=parent_id, model_id=model_id, protocol_id=protocol_id,
               dt_fs=float(dt_fs), length_unit=length_unit, source_prefix=prefix,
               source_sha256=source_sha256)
    data = json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                      allow_nan=False).encode("utf-8") + b"\n"
    with dest.open("xb") as f:
        f.write(data)
    return dest
