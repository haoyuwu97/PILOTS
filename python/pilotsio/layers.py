"""Map paired, folded particle counts onto two plane-parallel device layers."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re

from .histograms import _name, _object, _require


def _encode(obj):
    return (json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                       allow_nan=False) + "\n").encode("utf-8")


def _positive(x):
    return type(x) in (int, float) and math.isfinite(x) and x > 0


def _overlap(counts, cells):
    """Return integer mass numerators with denominator 'cells'."""
    bins = len(counts)
    mass = [0] * cells
    for j, value in enumerate(counts):
        start, end = j * cells, (j + 1) * cells
        for i in range(start // bins, (end - 1) // bins + 1):
            length = min(end, (i + 1) * bins) - max(start, i * bins)
            mass[i] += value * length
    return mass


def project(doc, *, document_sha256, fold_coordinate, interface_bin, reverse,
            layer_names, thickness_nm, cells, mean_mol_m3, blocks, uniform_fraction=0):
    """Project a half-open range of blocks. Device layers are in increasing z."""
    _require(doc["schema"] == "pilotsio.folded_blocks.v1", "unsupported input schema")
    _require(hashlib.sha256(_encode(doc)).hexdigest() == document_sha256,
             "folded document SHA-256 mismatch")
    ids = ("parent_id", "model_id", "protocol_id")
    _require(all(_name(doc[k]) for k in ids) and re.fullmatch("[0-9a-f]{64}", doc["source_sha256"]),
             "missing input provenance")
    _require(doc["length_unit"] == "angstrom" and _positive(doc["dt_fs"]), "invalid source units")
    _require(_name(fold_coordinate) and doc["fold_coordinate"] == fold_coordinate
             and type(reverse) is bool, "invalid axis reference or orientation")
    species, inv = doc["species"], doc["inventory"]
    _require(isinstance(species, list) and species and all(_name(s) for s in species)
             and len(set(species)) == len(species) == len(inv)
             and all(type(v) is int and v > 0 for v in inv), "invalid species or inventory")
    _require(isinstance(mean_mol_m3, dict) and set(mean_mol_m3) == set(species)
             and all(_positive(x) for x in mean_mol_m3.values()), "invalid species stocks")
    edges = doc["fold_edges_fraction"]
    n = len(edges) - 1
    _require(type(interface_bin) is int and 0 < interface_bin < n,
             "interface must be an interior edge of the original folded grid")
    _require(edges[0] == 0 and edges[-1] == 1 and
             all(type(x) in (int, float) and abs(x - i / n) <= 1e-14
                 for i, x in enumerate(edges)), "expected uniform fractional bins")
    _require(all(isinstance(x, (list, tuple)) and len(x) == 2
                 for x in (cells, thickness_nm, layer_names, blocks)), "expected pairs")
    _require(all(_name(x) for x in layer_names) and len(set(layer_names)) == 2
             and all(type(v) is int and v > 0 for v in cells)
             and all(_positive(x) for x in thickness_nm), "invalid layer geometry")
    _require(type(uniform_fraction) in (int, float) and 0 <= uniform_fraction <= 1,
             "invalid mixing fraction")
    size, counts, steps = doc["block_size"], doc["counts"], doc["steps"]
    _require(type(size) is int and size > 0 and len(steps) == size * len(counts)
             and all(type(v) is int and v >= 0 for v in steps)
             and all(x < y for x, y in zip(steps, steps[1:])), "invalid sampling support")
    first, last = blocks
    _require(all(type(v) is int for v in blocks) and 0 <= first < last <= len(counts),
             "invalid block selection")
    for sample in counts:
        _require(len(sample) == len(species), "species axis mismatch")
        for row, total in zip(sample, inv):
            _require(len(row) == n and all(type(v) is int and v >= 0 for v in row)
                     and sum(row) == total * size, "invalid counts or inventory")
    window = counts[first:last]
    summed = {}
    concentrations = {}
    for k, s in enumerate(species):
        row = summed[s] = [sum(items) for items in zip(*(sample[k] for sample in window))]
        parts = [row[:interface_bin], row[interface_bin:]]
        if reverse:
            parts = [x[::-1] for x in reversed(parts)]
        concentrations[s] = []
        for part, h, t in zip(parts, cells, thickness_nm):
            # Normalize to each cell's own volume fraction, including unequal slabs.
            scale = mean_mol_m3[s] * (sum(thickness_nm) / t)
            layer_total = sum(part)
            total = sum(row)
            for m in _overlap(part, h):
                weighted = (1 - uniform_fraction) * (m / total) + uniform_fraction * (layer_total / total)
                c = scale * weighted
                _require(math.isfinite(c), "nonfinite projected concentration")
                concentrations[s].append(c)
    z = [0.0]
    for t, h in zip(thickness_nm, cells):
        start = z[-1]
        z.extend(start + t * (i / h) for i in range(1, h + 1))
    _require(math.isfinite(z[-1]) and all(x < y for x, y in zip(z, z[1:])),
             "device cells cannot be resolved")
    return dict(schema="pilotsio.layer_profile.v1", document_sha256=document_sha256,
                source_sha256=doc["source_sha256"], **{k: doc[k] for k in ids},
                species=species, steps=steps[size * first:size * last], dt_fs=doc["dt_fs"],
                block_size=size, blocks=blocks, window_counts=summed, inventory=inv,
                fold_coordinate=fold_coordinate, interface_bin=interface_bin, reverse=reverse,
                layer_names=layer_names, cells=cells, thickness_nm=thickness_nm,
                mean_mol_m3=mean_mol_m3, uniform_fraction=uniform_fraction,
                z_edges_nm=z, concentration_mol_m3=concentrations)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("document", "config", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    try:
        def read(path):
            return json.loads(path.read_bytes(), object_pairs_hook=_object)

        data = _encode(project(read(args.document), **read(args.config)))
        with args.output.open("xb") as stream:
            stream.write(data)
    except (OSError, KeyError, TypeError, ValueError, OverflowError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
