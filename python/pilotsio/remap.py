"""Conserve the amount per area when changing the mesh and thickness of two layers."""
import hashlib
import math
import re

from .histograms import _name, _require
from .layers import _encode


def _edges(values):
    _require(isinstance(values, (list, tuple)) and len(values) >= 2,
             "Each grid requires at least two edges in nm")
    _require(all(type(v) in (float, int) and math.isfinite(v) for v in values)
             and all(a < b for a, b in zip(values, values[1:])),
             "Edges must be finite and strictly increasing in nm")
    return list(values)


def _remap_layer(source, target, concentration):
    source_width = source[-1] - source[0]
    target_width = target[-1] - target[0]
    _require(math.isfinite(source_width) and math.isfinite(target_width),
             "Unresolvable layer thickness")
    # Normalize each domain independently. Sweep the two grids in O(ns+nt).
    source_u = [(x - source[0]) / source_width for x in source]
    target_u = [(x - target[0]) / target_width for x in target]
    _require(all(a < b for u in (source_u, target_u) for a, b in zip(u, u[1:])),
             "Cell edges collapse on the normalized coordinate")
    out = [0.] * (len(target) - 1)
    i = j = 0
    while i < len(concentration) and j < len(out):
        left = max(source_u[i], target_u[j])
        right_source, right_target = source_u[i+1], target_u[j+1]
        overlap = min(right_source, right_target) - left
        if overlap > 0:
            out[j] += concentration[i] * (source_width * overlap / (target[j+1] - target[j]))
        if right_source <= right_target:
            i += 1
        if right_target <= right_source:
            j += 1
    _require(all(math.isfinite(v) for v in out), "Nonfinite mapped concentration")
    return out


def remap_profile(profile, *, profile_sha256, expected_identity, target_edges_nm):
    """Remap a pilotsio.layer_profile.v1 to specified edges for each named layer.

    Concentrations use mol/m³ and edges use nm. expected_identity contains
    parent_id, model_id, protocol_id and the ordered species names. Each
    source layer stretches or contracts onto its whole target layer with
    fixed in-plane area. Adjacent target regions share an edge. Gaps,
    overlaps, absent regions and identity mismatches raise ValueError.
    """
    _require(isinstance(profile, dict) and profile.get('schema') == 'pilotsio.layer_profile.v1',
             "Expected pilotsio.layer_profile.v1")
    _require(profile_sha256 == hashlib.sha256(_encode(profile)).hexdigest(),
             "Source layer profile SHA-256 mismatch")
    ids = ('parent_id', 'model_id', 'protocol_id')
    species = profile.get('species')
    _require(isinstance(species, list) and species and all(_name(s) for s in species)
             and len(set(species)) == len(species), "Invalid source species")
    _require(all(_name(profile.get(k)) for k in ids), "Missing source identity")
    _require(expected_identity == {k: profile[k] for k in (*ids, 'species')},
             "Source identity or ordered species mismatch")
    for k in ('source_sha256', 'document_sha256'):
        _require(isinstance(profile.get(k), str) and re.fullmatch('[0-9a-f]{64}', profile[k]),
                 "Missing source digest")
    _require(profile.get('length_unit', 'nm') == 'nm' and
             profile.get('concentration_unit', 'mol/m3') == 'mol/m3',
             "Expected profile edges in nm and concentration in mol/m3")
    steps, dt_fs, blocks, block_size = (profile.get(k) for k in ('steps', 'dt_fs', 'blocks', 'block_size'))
    _require(isinstance(steps, list) and len(steps) > 0 and
             all(type(t) is int and t >= 0 for t in steps) and
             all(a < b for a, b in zip(steps, steps[1:])) and
             type(dt_fs) in (int, float) and math.isfinite(dt_fs) and dt_fs > 0 and
             isinstance(blocks, (tuple, list)) and len(blocks) == 2 and
             all(type(b) is int for b in blocks) and 0 <= blocks[0] < blocks[1] and
             type(block_size) is int and block_size > 0 and
             len(steps) == block_size * (blocks[1]-blocks[0]), "Invalid temporal support")
    layers, cells = profile.get('layer_names'), profile.get('cells')
    _require(isinstance(layers, (tuple, list)) and len(layers) == 2 and
             all(_name(s) for s in layers) and layers[0] != layers[1], "Invalid source layers")
    _require(isinstance(cells, (tuple, list)) and len(cells) == 2 and
             all(type(n) is int and n > 0 for n in cells), "Invalid source cell counts")
    source = _edges(profile.get('z_edges_nm'))
    _require(sum(cells) == len(source) - 1, "Source layer count and edge mismatch")
    source_grids = (source[:cells[0]+1], source[cells[0]:])
    thickness = profile.get('thickness_nm')
    _require(isinstance(thickness, (tuple, list)) and len(thickness) == 2
             and all(type(t) in (int, float) and math.isfinite(t) and t > 0
                     and math.isclose(grid[-1]-grid[0], t, rel_tol=1e-12)
                     for grid,t in zip(source_grids, thickness)), "Source thickness and edge mismatch")
    _require(isinstance(target_edges_nm, dict) and set(target_edges_nm) == set(layers),
             "Supply one target grid per source layer")
    targets = [_edges(target_edges_nm[name]) for name in layers]
    _require(targets[0][-1] == targets[1][0], "Adjacent target layers must share exactly one boundary")
    values = profile.get('concentration_mol_m3')
    _require(isinstance(values, dict) and set(values) == set(species),
             "Source concentrations and species mismatch")
    output, areal = {}, {}
    for name in species:
        row = values[name]
        _require(isinstance(row, (list, tuple)) and len(row) == sum(cells) and
                 all(type(v) in (int, float) and math.isfinite(v) and v >= 0 for v in row),
                 "Source concentrations must be finite and nonnegative on every cell")
        output[name], areal[name] = [], {}
        for layer, src, dst, c in zip(layers, source_grids, targets,
                                       (row[:cells[0]], row[cells[0]:])):
            mapped = _remap_layer(src, dst, c)
            output[name].extend(mapped)
            original = math.fsum(v * ((b-a)*1e-9) for v,a,b in zip(c, src, src[1:]))
            result = math.fsum(v * ((b-a)*1e-9) for v,a,b in zip(mapped, dst, dst[1:]))
            _require(math.isclose(original, result, rel_tol=1e-11), "Regional amount per area mismatch")
            areal[name][layer] = result
    return dict(schema='pilotsio.remapped_layer_profile.v1', profile_sha256=profile_sha256,
                **{k:profile[k] for k in (*ids, 'species', 'source_sha256', 'document_sha256',
                                          'steps', 'dt_fs', 'blocks', 'block_size')},
                layer_names=list(layers), source_z_edges_nm=source,
                source_interface_nm=source[cells[0]], z_edges_nm=targets[0]+targets[1][1:],
                cells=[len(g)-1 for g in targets], thickness_nm=[g[-1]-g[0] for g in targets],
                concentration_mol_m3=output, areal_mol_m2=areal)
