"""Convert paired native probe counts to a dimensionless insertion cost."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

from .results import PilotsResults

_COLUMNS = "timestep u_bin v_bin n_access n_trials".split()
_METHOD = {
    "algorithm": "mt19937(seed) restarted each frame, (draw + 0.5) / 2^32, u_bin,v_bin,trial,u,v,w",
    "exclusion": "minimum-image distance to any selected center < cutoff",
    "support": "uniform in each zero-based fractional u,v cell and full w depth",
    "periodic_boundaries": "pp pp pp",
    "length_unit": "angstrom",
}


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _read_counts(path, shape, trials, window, first, last, stats, stride, coarsen_uv):
    """Validate every native row, retaining one output grid and the measured clock."""
    nu, nv = shape
    fu, fv = coarsen_uv
    start, end = window
    cells = nu * nv
    _require(path.stat().st_size >= (end - start + 1) * cells, "truncated count table")
    counts = [[0] * (nv // fv) for _ in range(nu // fu)]
    times = []
    row = 0
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for line in stream:
            digest.update(line)
            if line.startswith(b"#") or not line.strip():
                continue
            step, u, v, hit, n = map(int, line.split())
            frame, cell = divmod(row, cells)
            _require((u, v) == divmod(cell, nv) and n == trials and 0 <= hit <= n,
                     "invalid cell order or count")
            if cell == 0:
                index = start + frame
                _require(index <= end and (not times or step > times[-1]),
                         "unexpected frame or non-increasing timestep")
                _require(stats["timestep_first"] <= step <= stats["timestep_last"],
                         "timestep outside run")
                if stride is not None:
                    _require(step == stats["timestep_first"] + index * stride, "timestep stride mismatch")
                if index == 0:
                    _require(step == stats["timestep_first"], "first timestep mismatch")
                if index == stats["frames"] - 1:
                    _require(step == stats["timestep_last"], "last timestep mismatch")
                if times:
                    _require(stats["timestep_delta_min"] <= step - times[-1] <= stats["timestep_delta_max"],
                             "timestep interval outside run support")
                times.append(step)
            _require(step == times[-1], "mixed time steps in one grid")
            if first <= step <= last:
                counts[u // fu][v // fv] += hit
            row += 1
    _require(row == cells * (end - start + 1), "incomplete count table")
    _require(first in times and last in times, "requested step is absent")
    return counts, times, digest.hexdigest()


def _cost(h, barrier):
    # Use the exact blocked limit even if exp(-barrier) underflows.
    if h == 0:
        return barrier
    if h == 1 or barrier == 0:
        return 0.0
    if barrier < 1 or h > 0.5:
        return -math.log1p((1 - h) * math.expm1(-barrier))
    return -math.log(h + (1 - h) * math.exp(-barrier))


def _check_run(run):
    meta = run["reader_metadata"]
    stats = run["frame_stats"]
    frames = stats["frames"]
    _require(run["frame_count_status"] == "verified" and type(frames) is int and
             frames == run["expected_frame_count"] == run["frames_processed"] and frames > 0,
             "probe export requires verified general.expected_frame_count")
    _require(run["input_format"] in ("lammps_metadata_v1", "pilots_frames_v1") and
             meta["analysis_length_unit"] == "angstrom" and
             meta["coordinates"] == "unwrapped_cartesian" and
             run["dt_unit"] == "s" and math.isclose(run["dt"], meta["step_seconds"]) and
             math.isfinite(meta["step_seconds"]) and meta["step_seconds"] > 0,
             "invalid position or clock metadata")
    for key in ("model_id", "parent_id", "protocol_id"):
        _require(isinstance(meta[key], str) and meta[key].strip(), "missing " + key)
    if run["input_format"] == "lammps_metadata_v1":
        unit, scale = {"real": ("fs", 1e-15), "metal": ("ps", 1e-12)}[meta["source_units_style"]]
        _require(meta["source_length_unit"] == "angstrom" and meta["source_time_unit"] == unit and
                 math.isclose(meta["source_timestep"] * scale, meta["step_seconds"]),
                 "inconsistent LAMMPS units")
    else:
        _require(meta["source_length_unit"] in ("nm", "angstrom"), "invalid frameset unit")
    species = meta["species"]
    _require(isinstance(species, dict) and species and
             all(str(int(t)) == t and int(t) > 0 and isinstance(s, str) and s.strip() for t, s in species.items()) and
             len(set(species.values())) == len(species), "invalid atom species mapping")
    stride = run.get("expected_timestep_stride")
    if stride is not None:
        _require(type(stride) is int and stride > 0, "invalid declared timestep stride")
    if frames > 1 and stride is not None:
        _require(stride == stats["timestep_delta_min"] == stats["timestep_delta_max"],
                 "observed stride does not match declared stride")
    if frames > 1 and stats["timestep_delta_min"] == stats["timestep_delta_max"]:
        stride = stats["timestep_delta_min"]
    return meta, stats, stride


def _field(results, instances, barrier, first, last, coarsen_uv):
    _require(type(first) is int and type(last) is int and first <= last,
             "first_step and last_step must be ordered integer timesteps")
    _require(type(barrier) in (float, int) and math.isfinite(barrier) and barrier >= 0,
             "barrier_kbt must be finite and nonnegative")
    _require(isinstance(coarsen_uv, (tuple, list)) and len(coarsen_uv) == 2 and
             all(type(f) is int and f > 0 for f in coarsen_uv),
             "coarsen_uv must be a pair of positive integers")
    fu, fv = coarsen_uv
    names = [instances] if isinstance(instances, str) else list(instances)
    _require(names and all(isinstance(n, str) and n for n in names), "supply measure instance names")
    # Snapshot the very bytes hashed, even if the caller previously cached an older index.
    raw = results.index_path().read_bytes()
    idx = json.loads(raw)
    reader = PilotsResults(results.output_dir, results.results_json_name, idx)
    _require(idx["schema_version"] == "1.0", "unsupported results index")
    run = idx["run"]
    meta, stats, stride = _check_run(run)
    frames = stats["frames"]
    grids, seeds, hashes, paths = [], [], {}, set()
    for name in names:
        matches = [m for m in idx["measures"] if m["instance"] == name]
        _require(len(matches) == 1 and matches[0]["type"] == "projected_accessibility",
                 "expected a unique projected_accessibility instance: " + name)
        m = matches[0]
        _require(len(m["outputs"]) == 1 and reader.dataset_columns(m) == _COLUMNS,
                 "unsupported cell count format")
        p = dict(m["params"])
        _require(all(isinstance(value, str) for value in p.values()), "invalid measure parameters")
        seed = int(p.pop("seed"))
        _require(0 <= seed < 2**32 and seed not in seeds, "invalid or duplicate seed")
        signature = (p, m["selection"], m["n_selected"])
        if not seeds:
            expected = signature
            _require(m["selection"] and m["n_selected"] > 0, "missing obstacle selection")
            axes = [p["axis_" + a] for a in "uvw"]
            _require(sorted(axes) == list("xyz"), "invalid axes")
            _require(all(p[k] == v for k, v in _METHOD.items()), "unsupported integration protocol")
            cutoff = float(p["cutoff"])
            box = [[float(p[a + "lo"]), float(p[a + "hi"])] for a in "xyz"]
            _require(math.isfinite(cutoff) and cutoff > 0 and
                     all(hi > lo and math.isfinite(hi - lo) for lo, hi in box), "invalid geometry")
            nu, nv, trials = [int(p[k]) for k in ("n_u_bins", "n_v_bins", "samples_per_cell")]
            _require(all(0 < k < 2**32 for k in (nu, nv, trials)), "invalid dimensions or trials")
            _require(nu % fu == 0 and nv % fv == 0,
                     "coarsen_uv factors must divide the respective native grid dimensions")
            start, end = int(p["frame_start"]), int(p["frame_end"])
            if end == -1:
                end = frames - 1
            _require(0 <= start <= end < frames, "invalid measure frame range")
        _require(signature == expected, "incompatible probe selection, window or geometry")
        path = reader.dataset_path(m).resolve(strict=True)
        _require(path not in paths, "duplicate count file")
        paths.add(path)
        counts, times, hashes[name] = _read_counts(
            path, (nu, nv), trials, (start, end), first, last, stats, stride, (fu, fv)
        )
        if not seeds:
            clock = times
        _require(times == clock, "different probe timelines")
        grids.append(counts)
        seeds.append(seed)
    steps = [t for t in clock if first <= t <= last]
    out_u, out_v = nu // fu, nv // fv
    samples = trials * fu * fv
    per_seed = samples * len(steps)
    h = [[sum(g[u][v] for g in grids) / (per_seed * len(seeds))
          for v in range(out_v)] for u in range(out_u)]
    field = {
        "pilotsio_probe_version": 1, "label_class": "MORPHOLOGY_CONDITIONAL_PROBE",
        "reference": "zero cost in an entirely accessible cell", "barrier_kbt": float(barrier),
        "reader_metadata": meta, "steps": steps, "axes_uvw": axes, "box_xyz_angstrom": box,
        "shape_uv": [out_u, out_v], "cutoff_angstrom": cutoff, "selection": m["selection"],
        "n_selected": m["n_selected"], "integration": dict(_METHOD),
        "averaging": "equal frame and seed weights before the logarithm",
        "seeds": seeds, "samples_per_cell": samples, "n_trials_per_cell_per_seed": per_seed,
        "n_access_per_seed": grids, "h": h, "w_kbt": [[_cost(x, barrier) for x in row] for row in h],
        "index_sha256": hashlib.sha256(raw).hexdigest(), "table_sha256": hashes,
        "source_frames_verified": False,
    }
    if (fu, fv) != (1, 1):
        field.update(
            pilotsio_probe_version=2, coarsen_uv=[fu, fv],
            native_shape_uv=[nu, nv], native_samples_per_cell=trials,
            aggregation="Integration uses the native grid. Aligned blocks starting at (0, 0) "
                        "pool integer counts within each seed before computing h and w_kbt.",
        )
    return field


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_dir", type=Path)
    parser.add_argument("instances", nargs="+")
    parser.add_argument("--first-step", required=True, type=int)
    parser.add_argument("--last-step", required=True, type=int)
    parser.add_argument("--barrier-kbt", required=True, type=float)
    parser.add_argument("--coarsen-uv", nargs=2, type=int, metavar=("U", "V"), default=(1, 1),
                        help="pool aligned U by V blocks of native cells (default 1 by 1)")
    args = parser.parse_args()
    try:
        field = PilotsResults(args.results_dir).probe_field(
            args.instances, first_step=args.first_step, last_step=args.last_step,
            barrier_kbt=args.barrier_kbt, coarsen_uv=args.coarsen_uv)
        print(json.dumps(field, allow_nan=False, separators=(",", ":")))
    except (OSError, ValueError) as ex:
        parser.error(str(ex))


if __name__ == "__main__":
    main()
