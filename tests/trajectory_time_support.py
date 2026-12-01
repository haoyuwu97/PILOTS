"""Exercise trajectory chronology and optional saved-frame spacing through the CLI."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


RDF = """[measure.rdf]
group = all
dr = 0.25
r_max = 1.0
output = rdf.dat
"""
MSD = """[measure.msd]
group = all
correlator = exact
lag_axis = timestep
remove_drift = false
frame_end = 10
output = msd.dat
"""


def dump(steps):
    frames = []
    for i, step in enumerate(steps):
        # Constant separation of 0.5 in all frames. Translation supplies a nonzero MSD.
        frames.append(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n2\n"
                      "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
                      f"ITEM: ATOMS id type xu yu zu\n1 1 {i} 1 1\n2 1 {i + 0.5} 1 1\n")
    return "".join(frames)


def run(cli, work, steps, *, general="", measure=RDF, error=None):
    work.mkdir(exist_ok=True)
    (work / "data.dump").write_text(dump(steps), encoding="ascii")
    (work / "run.ini").write_text(
        "[general]\ninput = data.dump\ndt = 0.5\noutput_dir = out\n"
        + general + "[groups]\nall = type:*\n" + measure, encoding="ascii")
    proc = subprocess.run([cli, "--config", "run.ini"], cwd=work, capture_output=True,
                          env={**os.environ, "OMP_NUM_THREADS": "1"}, text=True, timeout=40)
    if error:
        if proc.returncode == 0 or error.lower() not in proc.stderr.lower():
            raise AssertionError(f"{work.name}: expected {error!r}, got exit {proc.returncode}, {proc.stderr}")
        return
    if proc.returncode != 0:
        raise AssertionError(f"{work.name}: {proc.stderr}")
    return json.loads((work / "out/results.json").read_text())["run"]


def check_static(cli, root):
    # An irregular saved grid is valid for this static observable.
    work = root / "irregular"
    result = run(cli, work, (-3, 0, 7))
    stats = result["frame_stats"]
    assert result["frames_processed"] == 3 and result["expected_timestep_stride"] is None
    assert (stats["timestep_delta_min"], stats["timestep_delta_max"]) == (3, 7)
    assert not stats["is_uniform_stride"]
    rows = [line.split() for line in (work / "out/rdf.dat").read_text().splitlines()
            if line and not line.startswith("#")]
    assert int(rows[-1][5]) == 3 and math.isclose(float(rows[-1][4]), 1.0)

    stride = "expected_timestep_stride = 3\n"
    result = run(cli, root / "regular", (-3, 0, 3), general=stride)
    assert result["frame_stats"]["timestep_delta_mean"] == result["expected_timestep_stride"] == 3
    # The malformed pair occurs before the measure's first selected frame.
    late = RDF + "frame_start = 2\n"
    run(cli, root / "duplicate", (4, 4, 6), measure=late, error="strictly increasing")
    run(cli, root / "reversed", (4, 3, 6), measure=late, error="strictly increasing")
    run(cli, root / "missing", (1, 4, 10), general=stride, error="expected_timestep_stride")
    run(cli, root / "invalid-stride", (1,), general="expected_timestep_stride = 0\n",
        error="expected_timestep_stride")
    # Each adjacent gap fits int64, yet the full lag between endpoints does not.
    lo = -(1 << 63)
    # Success near an int64 endpoint also tests the absence of float step comparisons.
    high = (1 << 63) - 1
    edge = run(cli, root / "edge", (high - 1, high), general="expected_timestep_stride = 1\n")
    assert edge["frame_stats"]["timestep_last"] == high
    run(cli, root / "span", (lo, -1, 0), error="timestep span")


def check_msd_support(cli, root):
    work = root / "ordinal"
    run(cli, work, (0, 1, 3, 4), measure=MSD.replace("lag_axis = timestep", "lag_axis = frame"))
    index = json.loads((work / "out/results.json").read_text())
    table = index["measures"][0]["outputs"][0]
    names = table["columns"]
    assert names[-2:] == ["min_dtimestep", "max_dtimestep"], names
    lines = (work / "out/msd.dat").read_text().splitlines()
    header = next(line for line in lines if line.startswith("# columns:"))
    assert header.partition(":")[2].split() == names
    rows = [dict(zip(names, line.split()))
            for line in lines if line and not line.startswith("#")]
    lag_one = next(row for row in rows if float(row["lag"]) == 1)
    assert int(lag_one["count_pairs"]) == 3
    assert (int(lag_one["min_dtimestep"]), int(lag_one["max_dtimestep"])) == (1, 2)
    assert math.isclose(float(lag_one["mean_dtimestep"]), 4 / 3, rel_tol=1e-12)


def check_resume(cli, root):
    work = root / "resume"
    prefix = (5, 7, 9)
    settings = "expected_timestep_stride = 2\n"
    run(cli, work, prefix, general=settings + "checkpoint_out = state.bin\n", measure=MSD)
    before = {name: (work / "out" / name).read_bytes()
              for name in ("state.bin", "msd.dat", "results.json")}
    resume = settings + "checkpoint_out = next.bin\nresume_from = state.bin\n"
    # A saved prefix may still be valid when the first appended frame is not.
    for step, diagnostic in ((9, "strictly increasing"), (7, "strictly increasing"),
                             (13, "expected_timestep_stride")):
        run(cli, work, (*prefix, step), general=resume, measure=MSD, error=diagnostic)
        for name, data in before.items():
            assert (work / "out" / name).read_bytes() == data, name
        assert not (work / "out/next.bin").exists()
    whole = (*prefix, 11, 13)
    resumed = run(cli, work, whole, general=resume, measure=MSD)
    fresh = root / "whole"
    reference = run(cli, fresh, whole, general=settings, measure=MSD)
    assert resumed["frame_stats"] == reference["frame_stats"]
    assert (work / "out/msd.dat").read_bytes() == (fresh / "out/msd.dat").read_bytes()


def main(cli):
    with tempfile.TemporaryDirectory(prefix="pilots-time-") as tmp:
        root = Path(tmp)
        check_static(cli, root)
        check_resume(cli, root)
        check_msd_support(cli, root)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
