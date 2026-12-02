"""Check atom-resolved counts, their summary statistics and incomplete runs."""
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys
from tempfile import TemporaryDirectory


LARGE_ID = 2**53 + 1  # Would round down if the ID passed through a double.
STEPS = (16, 20, 27)
COUNTS = ({LARGE_ID: 2, 17: 1, 23: 0},
          {LARGE_ID: 0, 17: 0, 23: 1},
          {LARGE_ID: 0, 17: 0, 23: 0})
GENERAL = """[general]
input = sites.dump
dt = 0.125
output_dir = out
flush_every_frames = 1
expected_frame_count = 3
[groups]
centers = type:1
"""
MEASURE = "type = coordination\ngroup = centers\ngroup_b = all\nr_cut = 1\n"
SITE = "[measure.sites]\n" + MEASURE + "output_mode = per_center\n"
SITE_COLUMNS = "frame timestep time atom_id cn"
SUMMARY_COLUMNS = "frame timestep time mean_cn std_cn bound_fraction total_contacts"


def frame(index, tilted):
    box = ("xy xz yz pp pp pp\n0 10 2\n0 8 0\n0 8 0" if tilted
           else "pp pp pp\n0 8\n0 8\n0 8")
    # In frame 0, center 17 lies exactly on the cutoff from LARGE_ID.
    # Subtracting the lattice vector (xy, 8, 0) puts site 43 within 0.75
    # of LARGE_ID. Ignoring xy would miss this contact in the tilted cell.
    neighbor = (f"{3 if tilted else 1} 7.25 1", "6 4 5", "6 4 5.125")[index]
    atoms = [f"{LARGE_ID} 1 1 0 1", f"43 2 {neighbor}",
             f"17 1 1 0 {2 if index == 0 else 3}", "23 1 6 4 4"]
    atoms = atoms[index:] + atoms[:index]
    return (f"ITEM: TIMESTEP\n{STEPS[index]}\nITEM: NUMBER OF ATOMS\n4\n"
            f"ITEM: BOX BOUNDS {box}\nITEM: ATOMS id type xu yu zu\n" + "\n".join(atoms) + "\n")


def run(cli, work, config, dump, error=None):
    (work / "run.ini").write_text(config, encoding="ascii")
    (work / "sites.dump").write_text(dump, encoding="ascii")
    proc = subprocess.run([cli, "--config", "run.ini"], cwd=work, text=True, capture_output=True,
                          env={**os.environ, "OMP_NUM_THREADS": "1"}, timeout=15)
    if error:
        assert proc.returncode != 0 and error in proc.stderr, (error, proc.stderr)
    else:
        assert proc.returncode == 0, proc.stderr


def table(out, descriptor, name, columns):
    assert descriptor["type"] == "coordination" and descriptor["n_selected"] == 3
    dataset, = descriptor["outputs"]
    assert dataset["columns"] == columns.split(), dataset
    lines = (out / name).read_text().splitlines()
    prefix = "# " if columns == SITE_COLUMNS else "# columns: "
    assert any(line.split() == (prefix + columns).split() for line in lines), name
    return [line.split() for line in lines if line.strip() and not line.startswith("#")]


def verify(cli, work, dump):
    run(cli, work, GENERAL + SITE + "[measure.legacy]\n" + MEASURE +
        "[measure.explicit]\n" + MEASURE + "output_mode = summary\noutput = summary.dat\n" +
        "[measure.window]\n" + MEASURE + "output_mode = per_center\nframe_start = 1\nframe_end = 1\n",
        dump)
    out = work / "out"
    index = json.loads((out / "results.json").read_text())
    assert index["run"]["frame_count_status"] == "verified"
    measures = {m["instance"]: m for m in index["measures"]}
    sites = table(out, measures["sites"], "sites.dat", SITE_COLUMNS)
    assert measures["sites"]["params"]["output_mode"] == "per_center"
    assert len(sites) == len(STEPS) * len(COUNTS[0])
    counts = [{} for _ in STEPS]
    for frame_id, step, time, atom_id, cn in sites:
        i = int(frame_id)
        assert 0 <= i < len(STEPS) and int(step) == STEPS[i] and float(time) == STEPS[i] * 0.125
        assert int(atom_id) not in counts[i]
        counts[i][int(atom_id)] = int(cn)
    assert tuple(counts) == COUNTS, counts
    window = table(out, measures["window"], "window.dat", SITE_COLUMNS)
    assert window == [row for row in sites if row[0] == "1"]
    summary = table(out, measures["legacy"], "coordination.dat", SUMMARY_COLUMNS)
    assert (out / "coordination.dat").read_bytes() == (out / "summary.dat").read_bytes()
    assert len(summary) == len(STEPS)
    for i, row in enumerate(summary):
        values = list(counts[i].values())
        expected = (i, STEPS[i], STEPS[i] * 0.125, statistics.mean(values),
                    statistics.pstdev(values), sum(v > 0 for v in values) / len(values), sum(values))
        assert len(row) == len(expected)
        assert all(math.isclose(float(v), x, rel_tol=1e-12) for v, x in zip(row, expected)), row


def exercise(cli, root):
    for tilted in (False, True):
        work = root / ("tilted" if tilted else "orthogonal")
        work.mkdir()
        dump = "".join(frame(i, tilted) for i in range(len(STEPS)))
        verify(cli, work, dump)

    # A failed rerun must leave the previous complete per-center table intact,
    # even when every frame requests an intermediate flush.
    path = work / "out" / "sites.dat"
    previous = b"# previous run\n" + path.read_bytes()
    path.write_bytes(previous)
    config = GENERAL + SITE
    for ini, data, error in (
        (config.replace("per_center", "unknown"), dump, "output_mode"),
        (config.replace("r_cut = 1", "r_cut = 1e200"), dump, "r_cut"),
        (config.replace("expected_frame_count = 3", "follow = true"), dump, "follow"),
        (config, dump.replace(str(LARGE_ID), "0"), "positive atom IDs"),
        (config, dump.replace("17 1 1 0 3", "18 1 1 0 3"), "atom id not found"),
        (config.replace("[general]", "[general]\nexpected_timestep_stride = 4"),
         dump, "expected_timestep_stride"),
        (config, dump.rsplit("ITEM: TIMESTEP", 1)[0], "expected_frame_count"),
        (config, dump.rsplit("\n", 2)[0] + "\n", "EOF"),
        (config + "frame_end = 3\n", dump, "frame window"),
    ):
        run(cli, work, ini, data, error)
        assert path.read_bytes() == previous, error
        assert not list(path.parent.glob("sites.dat*.tmp*")), error


if __name__ == "__main__":
    with TemporaryDirectory(prefix="pilots-coordination-") as tmp:
        exercise(Path(sys.argv[1]).resolve(), Path(tmp))
