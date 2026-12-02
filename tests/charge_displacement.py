"""Check finite-lag charge moments and exact checkpoint recovery on paired ions."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def trajectory(direction, charges=(2, 2, 2, 2), z_step=0):
    # In the xy plane the anion follows or counters the cation.
    frames = []
    for i, step in enumerate((0, 1, 3, 4)):
        rows = [f"7 1 {charges[i]} {i} {2*i} {z_step*i}",
                f"9 2 -2 {4+direction*i} {8+direction*2*i} 1"]
        if i % 2:
            rows.reverse()
        frames.append(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n2\n"
                      "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
                      "ITEM: ATOMS id type q xu yu zu\n" + "\n".join(rows) + "\n")
    return "".join(frames)


def run(cli, root, name, data, kind="charge_displacement", options="", error=None,
        correlator="exact", general="", axis="frame"):
    work = root / name
    work.mkdir(exist_ok=True)
    (work / "ions.dump").write_text(data, encoding="ascii")
    (work / "run.ini").write_text(
        f"[general]\ninput = ions.dump\noutput_dir = out\ndt = 0.5\n{general}"
        "[groups]\nions = type:*\n[measure.ions]\n"
        f"type = {kind}\ngroup = ions\nlag_axis = {axis}\ncorrelator = {correlator}\n"
        f"frame_end = 3\noutput = charge.dat\n{options}", encoding="ascii")
    proc = subprocess.run([cli, "--config", "run.ini"], cwd=work, capture_output=True,
                          text=True, timeout=30, env={**os.environ, "OMP_NUM_THREADS": "1"})
    if error:
        assert proc.returncode and error in proc.stderr.lower(), (name, proc.stderr)
        # Runner can write a startup index before a later frame is rejected.
        index = work / "out/results.json"
        if index.exists():
            assert json.loads(index.read_text())["run"]["frames_processed"] < 4, name
        return
    assert proc.returncode == 0, (name, proc.stderr)
    measures = json.loads((work / "out/results.json").read_text())["measures"]
    measure, = [m for m in measures if m["type"] == kind]
    assert measure["supports_checkpoint"] == (kind == "charge_displacement"), measure
    dataset, = measure["outputs"]
    columns = dataset["columns"]
    lines = (work / "out/charge.dat").read_text().splitlines()
    header, = [line.removeprefix("# columns:").split() for line in lines if line.startswith("# columns:")]
    assert header == columns and measure["type"] == kind, (header, measure)
    rows = []
    for line in lines:
        if line and not line.startswith("#"):
            values = [float(x) for x in line.split()]
            assert len(values) == len(columns), line
            rows.append(dict(zip(columns, values)))
    return rows


def check_moments(cli, root, direction):
    name = "cotranslation" if direction == 1 else "countertranslation"
    raw = run(cli, root, name, trajectory(direction))
    einstein = run(cli, root, name + "-einstein", trajectory(direction),
                   kind="conductivity_einstein", options="kbt = 2\n")
    assert len(raw) == len(einstein) == 3
    for lag, (moment, legacy) in enumerate(zip(raw, einstein), 1):
        # The signed displacement of the pair is 0 or 4*(1,2,0) per interval.
        # Summing the squared single-ion contributions gives (8,32,0) either way.
        scale = lag**2
        xx = (0 if direction == 1 else 16) * scale
        total = 5 * xx
        expected = {"lag": lag, "m_xx": xx, "m_yy": 4*xx, "m_zz": 0, "m_total": total,
                    "self_xx": 8*scale, "self_yy": 32*scale, "self_zz": 0,
                    "self_total": 40*scale, "distinct_total": total - 40*scale,
                    "count_pairs": 4-lag}
        for key, value in expected.items():
            assert moment[key] == legacy[key] == value, (name, lag, key, moment, legacy)
        minimum, maximum, mean = [(1, 2, 4/3), (3, 3, 3), (4, 4, 4)][lag-1]
        assert (moment["min_dtimestep"], moment["max_dtimestep"]) == (minimum, maximum)
        assert math.isclose(moment["mean_dtimestep"], mean)
        assert math.isclose(moment["time"], 0.5*mean)
        assert not any(k.startswith("sigma") or k == "haven_ratio" for k in moment)
        # Existing output retains its three-dimensional normalization (V=1000).
        assert math.isclose(legacy["sigma_total"], total/(6*1000*2*moment["time"]))


def check_resume(cli, root, direction, axis):
    # Moving just the cation along z exercises both zz channels without
    # altering the signed distinct term from motion in the xy plane.
    data = trajectory(direction, z_step=3)
    # Stop exactly when the first periodic checkpoint is due.
    interval = 2 if axis == "frame" else 1
    next_step = (0, 1, 3, 4)[interval]
    prefix = data[:data.index(f"ITEM: TIMESTEP\n{next_step}\n")]
    msd = ("[measure.motion]\ntype = msd\ngroup = ions\ncorrelator = exact\n"
           "remove_drift = false\nframe_end = 3\noutput = msd.dat\n")
    inventory = f"expected_frame_count = 4\nflush_every_frames = {interval}\n"
    whole, split = "whole-" + axis, "split-" + axis
    run(cli, root, whole, data, general=inventory, options=msd, axis=axis)
    save = inventory + "checkpoint_out = state.bin\n"
    run(cli, root, split, prefix, general=save, options=msd, axis=axis,
        error="expected_frame_count")
    out = root / split / "out"
    pending = json.loads((out / "results.json").read_text())["run"]
    assert pending["frames_processed"] == interval and pending["frame_count_status"] == "pending"
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    assert before["state.bin"]

    resume = inventory + "resume_from = state.bin\ncheckpoint_out = next.bin\n"
    if axis == "frame":
        # A same-length edit in the second frame must fail prefix validation.
        edited = data.replace("7 1 2 1 2 3\n", "7 1 2 9 2 3\n")
        changed = trajectory(direction, (2, 2, 1, 2), z_step=3)
        for invalid, error in [(edited, "prefix hash"), (changed, "charge changed")]:
            run(cli, root, split, invalid, general=resume, options=msd, error=error)
            assert {p.name: p.read_bytes() for p in out.iterdir()} == before
        for settings in (save, resume):
            run(cli, root, split, data, kind="conductivity_einstein", general=settings,
                options="kbt = 2\n" + msd, error="does not support checkpoint/resume")
            assert {p.name: p.read_bytes() for p in out.iterdir()} == before

    rows = run(cli, root, split, data, general=resume, options=msd, axis=axis)
    result = json.loads((out / "results.json").read_text())["run"]
    assert result["frames_processed"] == 4 and result["frame_count_status"] == "verified"
    assert (out / "state.bin").read_bytes() == before["state.bin"]
    assert (out / "next.bin").stat().st_size > 0
    for filename in ("charge.dat", "msd.dat"):
        assert (out / filename).read_bytes() == (root / whole / "out" / filename).read_bytes()
    # All six pairs survive, including those crossing the split.
    # Timestep bins 1 and 2 each span one frame.
    counts, spans = ([3, 2, 1], [1, 2, 3]) if axis == "frame" else ([2, 1, 2, 1], [1, 1, 2, 3])
    assert [r["count_pairs"] for r in rows] == counts
    for row, span in zip(rows, spans):
        assert row["m_zz"] == row["self_zz"] == 36 * span**2
        assert row["distinct_total"] == -direction * 40 * span**2


def main(cli, root):
    check_moments(cli, root, 1)
    check_moments(cli, root, -1)
    check_resume(cli, root, 1, "frame")
    check_resume(cli, root, -1, "timestep")
    for kind, options in [("charge_displacement", ""), ("conductivity_einstein", "kbt = 2\n")]:
        run(cli, root, "changing-" + kind, trajectory(1, (2, 2, 1, 2)),
            kind=kind, options=options, error="charge changed")
    run(cli, root, "nonfinite-charge", trajectory(1, (2, "nan", 2, 2)),
        error="non-finite charge")
    run(cli, root, "coarsening", trajectory(1), correlator="multitau", error="exact")
    run(cli, root, "thermal-normalization", trajectory(1), options="kbt = 2\n", error="kbt")
    run(cli, root, "missing-unwrapped", trajectory(1).replace("xu yu zu", "x y z"),
        error="image flags")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="pilots-charge-") as tmp:
        main(Path(sys.argv[1]).resolve(), Path(tmp))
