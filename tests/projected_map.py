"""Check projected number and charge maps on a four-frame software fixture."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


STEPS = [12, 19, 220, 222]
VOLUMES = [12, 24, 48, 96]
COLUMNS = "u_bin v_bin u_center_frac v_center_frac mean_weight mean_density n_frames"
NORMALIZATION = "mean_over_frames(cell_weight / (box_volume / (n_u_bins * n_v_bins)))"


def trajectory():
    # The 2 by 3 grid in z,x has unit area per bin. Only the depth y changes.
    # Positive and negative particles share a type. A third ID is excluded.
    # At xu=12 the wrapped x is 0, the left edge of bin 1. Wrapping
    # (xu+1)/3 after division loses precision. Check both neighbors too.
    edge = {(0, 7): 12 - 2**-49, (2, 7): 12, (2, 11): 12 + 2**-49}
    frames = []
    for i, (plus, minus) in enumerate([(0, 2), (2, 3), (1, 4), (5, 5)]):
        rows = ["17 2 9 0.25 1 0.25"]
        for atom, charge, cell in [(7, 2, plus), (11, -2, minus)]:
            u, v = divmod(cell, 3)
            x = edge.get((i, atom), v + 2.25)
            rows.append(f"{atom} 1 {charge} {x} 1 {u - 1.75}")
        if i % 2:
            rows.reverse()
        frames.append(f"ITEM: TIMESTEP\n{STEPS[i]}\nITEM: NUMBER OF ATOMS\n3\n"
                      f"ITEM: BOX BOUNDS pp pp pp\n-1 2\n0 {VOLUMES[i] // 6}\n0 2\n"
                      "ITEM: ATOMS id type q xu yu zu\n" + "\n".join(rows) + "\n")
    return "".join(frames)


def section(name, mode="charge", start=0, end=1, **overrides):
    params = dict(type="2d_map", group="pair", axis_u="z", axis_v="x",
                  n_u_bins=2, n_v_bins=3, mode=mode, frame_start=start,
                  frame_end=end, output=name + ".dat")
    params.update(overrides)
    return f"[measure.{name}]\n" + "".join(f"{k} = {v}\n" for k, v in params.items())


def run(cli, work, dump, maps, error=None):
    work.mkdir()
    (work / "pair.dump").write_text(dump, encoding="ascii")
    (work / "run.ini").write_text(
        "[general]\ninput = pair.dump\noutput_dir = out\ndt = 1\n"
        "expected_frame_count = 4\n[groups]\npair = type:1\n" + maps, encoding="ascii")
    proc = subprocess.run([cli, "--config", "run.ini"], cwd=work, capture_output=True,
                          text=True, timeout=30, env={**os.environ, "OMP_NUM_THREADS": "1"})
    if error:
        assert proc.returncode > 0 and error in proc.stderr, (work, proc.stderr)
    else:
        assert proc.returncode == 0, proc.stderr


def check(out, measure, mode, start, end, weights, densities):
    name = measure["instance"]
    assert measure["type"] == "2d_map" and measure["n_selected"] == 2, measure
    params = measure["params"]
    for key, value in dict(axis_u="z", axis_v="x", n_u_bins="2", n_v_bins="3", mode=mode,
                           frame_start=str(start), frame_end=str(end),
                           periodic_boundaries="pp pp pp",
                           density_normalization=NORMALIZATION).items():
        assert params[key] == value, (name, key, params)
    if mode == "charge":
        assert params["charge_field"] == "q", params
    dataset, = measure["outputs"]
    assert dataset["columns"] == COLUMNS.split(), dataset
    lines = (out / (name + ".dat")).read_text().splitlines()
    assert "# columns: " + COLUMNS in lines, name
    window = slice(start, end + 1 if end >= 0 else None)
    steps = STEPS[window]
    assert f"# first_timestep: {steps[0] if steps else 'N/A'}" in lines, name
    assert f"# last_timestep: {steps[-1] if steps else 'N/A'}" in lines, name
    rows = [list(map(float, line.split())) for line in lines if line and not line.startswith("#")]
    assert len(rows) == 6, rows
    for cell, row in enumerate(rows):
        u, v = divmod(cell, 3)
        assert len(row) == 7 and row[:2] == [u, v] and row[6] == len(steps), (name, row)
        assert math.isclose(row[2], (u + 0.5) / 2) and math.isclose(row[3], (v + 0.5) / 3)
        if steps:
            assert row[4:6] == [weights[cell], densities[cell]], (name, row)
        else:
            assert math.isnan(row[4]) and math.isnan(row[5]), (name, row)
    if steps:
        total = 2 if mode == "number" else 0
        assert sum(row[4] for row in rows) == total, name
        mean_inverse_bin_volume = sum(6 / v for v in VOLUMES[window]) / len(steps)
        assert sum(row[5] for row in rows) == total * mean_inverse_bin_volume, name


def main(cli, root):
    # In early bin 2 the signs cancel in mean weight only. In late bin 5
    # both ions occupy the same bin in the same frame and cancel in density too.
    cases = {
        "early_q": ("charge", 0, 1, [1, 0, 0, -1, 0, 0], [1/2, 0, -1/4, -1/4, 0, 0]),
        "early_n": ("number", 0, 1, [1/2, 0, 1, 1/2, 0, 0], [1/4, 0, 3/8, 1/8, 0, 0]),
        "late_q": ("charge", 2, 5, [0, 1, 0, 0, -1, 0], [0, 1/8, 0, 0, -1/8, 0]),
        "late_n": ("number", 2, 5, [0, 1/2, 0, 0, 1/2, 1], [0, 1/16, 0, 0, 1/16, 1/16]),
        "whole_q": ("charge", 0, -1, [1/2, 1/2, 0, -1/2, -1/2, 0],
                    [1/4, 1/16, -1/8, -1/8, -1/16, 0]),
        "empty": ("charge", 4, 5, None, None),
    }
    dump = trajectory()
    run(cli, root / "maps", dump, "".join(section(n, *args[:3]) for n, args in cases.items()))
    out = root / "maps" / "out"
    measures = json.loads((out / "results.json").read_text())["measures"]
    assert sorted(m["instance"] for m in measures) == sorted(cases)
    for measure in measures:
        check(out, measure, *cases[measure["instance"]])

    for name, settings, error in [
        ("axes", dict(axis_v="z"), "axis_v"),
        ("zero", dict(n_u_bins=0), "n_u_bins"),
        ("negative", dict(n_v_bins=-1), "n_v_bins"),
        ("overflow", dict(n_u_bins=2**32, n_v_bins=2**32), "n_u_bins"),
        ("reversed", dict(start=2, end=1), "frame_end"),
        ("projected_out", dict(slab_axis="y", halfcell_fold="true"), "slab_axis"),
    ]:
        run(cli, root / name, dump, section(name, **settings), error)
    run(cli, root / "nan", dump.replace("7 1 2 ", "7 1 nan "), section("nan"), "charge")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="pilots-map-") as directory:
        main(Path(sys.argv[1]).resolve(), Path(directory))
