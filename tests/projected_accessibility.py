"""Compare CLI cell counts with direct distances to every selected atom."""
import json
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile


BASE = """[general]
input = sites.dump
output_dir = out
expected_frame_count = 3
"""
METADATA = """input_format = lammps_metadata_v1
[lammps_metadata]
units = real
timestep = 1
model_id = sites
parent_id = box
protocol_id = translation
[lammps_species]
1 = obstacle
2 = guest
"""
SETTINGS = dict(axis_u="z", axis_v="x", n_u_bins=2, n_v_bins=4,
                cutoff=1.75, samples_per_cell=64, seed=5489)
COLUMNS = "timestep u_bin v_bin n_access n_trials"
LENGTHS = (8, 4, 16)
BOUNDS = "pp pp pp\n-4 4\n2 6\n-5 11\n"


def trials(seed):
    # Initialize Python's MT19937 with the single-word C++ seeding recurrence.
    state = [seed]
    for i in range(1, 624):
        x = state[-1]
        state.append((1812433253 * (x ^ (x >> 30)) + i) % 2**32)
    rng = random.Random(0)
    rng.setstate((3, tuple(state + [624]), None))
    for u in range(2):
        for v in range(4):
            for _ in range(64):
                a, b, c = [(rng.getrandbits(32) + 0.5) / 2**32 for _ in range(3)]
                yield u, v, (-4 + 2*(v + b), 2 + 4*c, -5 + 8*(u + a))


# Power-of-two lengths and bins give an exactly representable first trial.
# Its distance to the nearest obstacle equals the cutoff. The guest is ignored.
_, _, GUEST = next(trials(5489))
SITES = [(GUEST[0] + 1.75, GUEST[1], GUEST[2]), (3.75, 2.25, 10.75)]
FRAMES = [(10, SITES), (18, SITES), (29, [GUEST, (1.25, 4.75, 6.5)])]


def trajectory():
    dump = ""
    for step, sites in FRAMES:
        rows = []
        for i, (x, y, z) in enumerate(sites + [GUEST]):
            images = f"{i + 1} -3 2" if step == 18 else "0 0 0"
            rows.append(f"{7 + 4*i} {1 if i < 2 else 2} {x} {y} {z} {images}")
        if step == 18:
            rows.reverse()
        dump += (f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n3\n"
                 f"ITEM: BOX BOUNDS {BOUNDS}ITEM: ATOMS id type x y z ix iy iz\n"
                 + "\n".join(rows) + "\n")
    return dump


def expected(seed, frames):
    def distance_squared(p, q):
        delta = [abs(a - b) for a, b in zip(p, q)]
        return sum(min(d, size - d)**2 for d, size in zip(delta, LENGTHS))

    for step, sites in frames:
        counts = [0] * 8
        for u, v, p in trials(seed):
            if all(distance_squared(p, q) >= 1.75**2 for q in sites):
                counts[u * 4 + v] += 1
        for i, count in enumerate(counts):
            yield step, i // 4, i % 4, count, 64


def main(cli, root):
    dump = trajectory()

    def run(name, error=None, data=dump, metadata=METADATA, **overrides):
        work = root / name
        work.mkdir()
        params = dict(SETTINGS, **overrides)
        cfg = (BASE + metadata + "[groups]\nwall = type:1\n[measure.probe]\n"
               "type = projected_accessibility\ngroup = wall\noutput = counts.dat\n"
               + "".join(f"{k} = {v}\n" for k, v in params.items() if v is not None))
        (work / "run.ini").write_text(cfg, encoding="ascii")
        (work / "sites.dump").write_text(data, encoding="ascii")
        proc = subprocess.run([cli, "--config", "run.ini"], cwd=work, text=True,
                              capture_output=True, timeout=30,
                              env={**os.environ, "OMP_NUM_THREADS": "1"})
        if error:
            assert proc.returncode > 0 and error in proc.stderr, (name, proc.stderr)
            assert not (work / "out/counts.dat").exists(), name
            return
        assert proc.returncode == 0, (name, proc.stderr)
        measure, = json.loads((work / "out/results.json").read_text())["measures"]
        assert measure["type"] == "projected_accessibility" and measure["n_selected"] == 2
        params.update(axis_w="y", length_unit="angstrom", periodic_boundaries="pp pp pp")
        assert float(measure["params"]["cutoff"]) == params.pop("cutoff")
        for k, v in params.items():
            assert measure["params"][k] == str(v), (k, measure["params"])
        dataset, = measure["outputs"]
        assert dataset["columns"] == COLUMNS.split(), dataset
        lines = (work / "out/counts.dat").read_text().splitlines()
        assert "# " + COLUMNS in lines, name
        return [tuple(map(int, s.split())) for s in lines if s and not s.startswith("#")]

    rows = run("all")
    assert rows == list(expected(5489, FRAMES)), rows
    rows = run("window", frame_start=1, frame_end=1, seed=0)
    assert rows == list(expected(0, FRAMES[1:2])), rows
    rows = run("blocked", n_u_bins=1, n_v_bins=1, cutoff=20, samples_per_cell=5)
    assert rows == [(step, 0, 0, 0, 5) for step, _ in FRAMES], rows

    for key in ["seed", "samples_per_cell", "cutoff"]:
        run("missing_" + key, key, **{key: None})
    for key, value in [("axis_v", "z"), ("n_u_bins", 0), ("n_v_bins", -1),
                       ("seed", 2**32), ("samples_per_cell", 0), ("cutoff", 0)]:
        run("bad_" + key, key, **{key: value})
    run("no_units", "metadata", metadata="dt = 1\n")
    run("past_end", "window", frame_end=3)
    run("slab", "fully periodic", data=dump.replace("pp pp pp", "pp pp ff"))
    tilted = "xy xz yz pp pp pp\n-4 5 1\n2 6 0\n-5 11 0\n"
    run("tilt", "orthogonal", data=dump.replace(BOUNDS, tilted))
    run("resize", "fixed", data=dump.replace("-4 4\n", "-4 5\n", 1))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="pilots-probe-") as directory:
        main(Path(sys.argv[1]).resolve(), Path(directory))
