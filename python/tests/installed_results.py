"""Exercise a normally installed pilotsio and the installed CLI outside the source tree."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from pilotsio import PilotsConfig, PilotsResults, TrajectoryFrame, run, write_frameset


FIXTURES = Path(__file__).resolve().parents[2] / "tests"


def check_archives(root):
    copied = root / "historical output"
    shutil.copytree(FIXTURES / "configs/_out", copied)
    historical = PilotsResults(copied)
    assert historical.dataset_path("msd") == copied / "msd_all.dat"
    columns = historical.dataset_columns("msd")
    assert columns == ["lag", "time", "msd", "count_pairs", "sem", "n_blocks", "mean_dtimestep"]
    raw = historical.load_dataset_table("msd")
    assert raw[0][2] == 0.4375 and [row[4:6] for row in raw] == [[0, 1], [0, 0]]
    assert historical.load_msd_records("msd") == [
        dict(zip(columns, row), sem=None, sem_status="insufficient_blocks") for row in raw
    ]

    # Older CLI versions also record paths prefixed with a *relative* output_dir.
    # Keep the nested path including its name on either producer OS.
    (copied / "nested").mkdir()
    (copied / "msd_all.dat").rename(copied / "nested/table.dat")
    for dirname, dataset in [
        ("out", "out/nested/table.dat"),
        (r"C:\runs\out", r"C:\runs\out\nested\table.dat"),
        ("out", "nested/table.dat"),
    ]:
        idx = historical.load_index()
        idx["run"]["output_dir"] = dirname
        idx["measures"][0]["outputs"][0]["path"] = dataset
        assert historical.dataset_path("msd") == copied / "nested/table.dat"
        assert historical.load_dataset_table("msd")[1][2] == 1.375

    # An explicitly external file keeps its original location.
    external = root / "independent.dat"
    external.write_text("2 3\n")
    idx["run"]["output_dir"] = str(root / "original")
    idx["measures"][0]["outputs"][0]["path"] = str(external)
    assert historical.load_dataset_table("msd") == [[2.0, 3.0]]
    external.write_text("1 1 0.4375 2 0 0.5 1\n")
    try:
        historical.load_msd_records("msd")
    except ValueError:
        pass
    else:
        raise AssertionError("fractional n_blocks accepted")


def check_installed_cli(cli, root):
    source = (FIXTURES / "data/sample.dump").read_text()
    lines = source.splitlines()
    for i, line in enumerate(lines):
        if line == "ITEM: TIMESTEP":
            lines[i + 1] = str(600 * int(lines[i + 1]))
    dump = root / "sample.dump"
    dump.write_text("\n".join(lines) + "\n")
    config = PilotsConfig().general(dt=2e-15, expected_timestep_stride=600).group("all", "type:*")
    config.measure("corrected", type="msd", group="all", correlator="exact",
                   remove_drift=True, drift_group="all", block_size=2)
    for name, size, drift in [("disabled", 0, False), ("uniform", 1, False), ("varying", 1, True)]:
        config.measure(name, type="msd", group="all", correlator="exact",
                       block_size=size, remove_drift=drift, drift_group="all", output=f"{name}.dat")
    results = run(config, dump=dump, output_dir="generated", pilots_bin=cli,
                  workdir=root, omp_threads=1)
    assert results.find_measure("corrected")["n_selected"] == 4
    assert results.find_measure("corrected")["params"]["sem_min_blocks"] == "2"
    assert results.load_index()["run"]["frames_processed"] == 3
    expected = results.load_dataset_table("corrected")
    columns = results.dataset_columns("corrected")
    for i, row in enumerate(expected, 1):
        assert math.isclose(row[columns.index("time")], i * 1.2e-12, rel_tol=1e-12)
        assert row[columns.index("min_dtimestep")] == row[columns.index("max_dtimestep")] == i * 600
    assert [row[columns.index("msd")] for row in expected] == [0.4375, 1.375]
    disabled = results.load_msd_records("disabled")
    assert [(r["sem_status"], r["sem"]) for r in disabled] == [("disabled", None)] * 2
    # Both lag-one pair means are 1. Removing drift gives 1/2 and 3/8.
    # For two single-pair blocks the SEM is half the absolute difference.
    for name, sem in [("uniform", 0.0), ("varying", 1 / 16)]:
        first, last = results.load_msd_records(name)
        assert (first["lag"], first["n_blocks"], first["sem_status"]) == (1, 2, "block_estimate")
        assert math.isclose(first["sem"], sem, rel_tol=1e-12)
        assert (last["n_blocks"], last["sem_status"], last["sem"]) == (1, "insufficient_blocks", None)

    moved = root / "relocated"
    results.output_dir.rename(moved)
    archive = PilotsResults(moved)
    assert archive.load_dataset_table("corrected") == expected
    assert archive.load_msd_records("corrected") == [
        dict(zip(columns, row), sem=None, sem_status="insufficient_blocks") for row in expected
    ]
    assert archive.dataset_path("corrected").parent == moved


def check_coordination(cli, root):
    big = 2**53 + 1
    box = (0, 10, 0, 10, 0, 10, 0, 0, 0)
    frames = (TrajectoryFrame(big + 2*i, box, [(big, 1, 0, 0, 0), (8, 1, i, 0, 0)])
              for i in range(3))
    dump = root / "pair.frames"
    write_frameset(dump, frames, length_unit="angstrom", step_seconds=1e-15,
                   model_id="pair", parent_id="box", protocol_id="motion", species={1: "site"})
    config = PilotsConfig().general(input_format="pilots_frames_v1", dt=1e-15, expected_frame_count=3,
                                    expected_timestep_stride=2).group("sites", "type:1")
    config.measure("pair", type="coordination", group="sites", group_b="sites",
                   r_cut=1, output_mode="per_center", frame_start=1)
    results = run(config, dump=dump, output_dir="counts", pilots_bin=cli,
                  workdir=root, omp_threads=1)
    records = list(results.iter_coordination("pair"))
    assert len(records) == 4
    assert {(r["frame"], r["atom_id"], r["cn"], r["timestep"]) for r in records} == {
        (i, atom, 2-i, big + 2*i) for i in (1, 2) for atom in (8, big)}
    for r in records:
        assert all(type(r[k]) is int for k in ("frame", "atom_id", "cn", "timestep"))
        assert r["time"] == r["timestep"] * 1e-15

    def invalid():
        try:
            list(results.iter_coordination("pair"))
        except ValueError:
            return
        raise AssertionError("accepted invalid coordination output")

    path = results.dataset_path("pair")
    lines = path.read_text().splitlines()
    for broken in (lines[:-1], lines[:-2], lines + lines[-1:], lines[:-1] + lines[-2:-1]):
        path.write_text("\n".join(broken))
        invalid()
    for col, value in [(0, "0"), (1, str(big+3)), (2, "nan"), (2, "1"),
                       (3, "9"), (4, "-1"), (4, "2"), (4, "1.5"), (4, "")]:
        row = lines[-2].split()
        row[col] = value
        path.write_text("\n".join(lines[:-2] + [" ".join(row), lines[-1]]))
        invalid()
    path.write_text("\n".join(lines))
    results.load_index()["run"]["expected_frame_count"] = None
    invalid()


def check_probe_field(cli, root):
    # A neutral obstacle moves one column per frame. Its own cell is
    # completely blocked, the opposite column open, and neighbors mixed.
    steps = [17, 19, 21]
    dump = root / "obstacle.dump"
    dump.write_text("".join(
        f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n1\n"
        "ITEM: BOX BOUNDS pp pp pp\n-8 8\n-1 1\n-4 4\n"
        f"ITEM: ATOMS id type x y z ix iy iz\n7 1 {-6 + 4*i} 0 -2 0 0 0\n"
        for i, step in enumerate(steps)
    ), encoding="ascii")
    config = PilotsConfig().general(input_format="lammps_metadata_v1", dt=1e-15,
                                    expected_timestep_stride=2, expected_frame_count=3)
    config.update("lammps_metadata", dict(units="real", timestep=1, model_id="sites",
                                          parent_id="box", protocol_id="translation"))
    config.set("lammps_species", "1", "obstacle").group("wall", "type:1")
    for name, seed in [("a", 0), ("b", 5489)]:
        config.measure(name, type="projected_accessibility", group="wall", axis_u="z",
                       axis_v="x", n_u_bins=2, n_v_bins=4, cutoff=3.5,
                       samples_per_cell=32, seed=seed)
    results = run(config, dump=dump, output_dir="probes", pilots_bin=cli,
                  workdir=root, omp_threads=1)
    names = ["a", "b"]
    counts = {}
    for name in names:
        for line in results.dataset_path(name).read_text().splitlines():
            if line and not line.startswith("#"):
                step, u, v, hits, trials = map(int, line.split())
                counts[name, step, u, v] = hits, trials

    def check(measures, window, barrier):
        field = results.probe_field(measures, barrier_kbt=barrier,
                                    first_step=window[0], last_step=window[-1])
        json.dumps(field, allow_nan=False)
        assert field["steps"] == window and all(type(s) is int for s in field["steps"])
        for grid in (field["h"], field["w_kbt"]):
            assert isinstance(grid, list) and len(grid) == 2
            assert all(isinstance(row, list) and len(row) == 4 for row in grid)
        for u in range(2):
            for v in range(4):
                hits, trials = zip(*(counts[m, s, u, v] for m in measures for s in window))
                h = sum(hits) / sum(trials)
                w = -math.log(h + (1 - h) * math.exp(-barrier)) if h else barrier
                assert math.isclose(field["h"][u][v], h, rel_tol=1e-12)
                assert math.isclose(field["w_kbt"][u][v], w, rel_tol=1e-12, abs_tol=1e-14)
        return field

    single = check(names, [17], 4)["h"]
    assert single[0][0] == 0 and single[0][2] == 1
    assert single != check(["a"], [17], 4)["h"]
    window = check(names, [17, 19], 4)
    assert single != window["h"]
    assert window["seeds"] == [0, 5489] and window["n_trials_per_cell_per_seed"] == 64
    assert window["index_sha256"] == hashlib.sha256(results.index_path().read_bytes()).hexdigest()
    assert window["table_sha256"] == {
        name: hashlib.sha256(results.dataset_path(name).read_bytes()).hexdigest() for name in names
    }
    assert window["source_frames_verified"] is False
    command = [sys.executable, "-m", "pilotsio.probe", str(results.output_dir), *names,
               "--first-step", "17", "--last-step", "19", "--barrier-kbt", "4"]
    output = subprocess.check_output(command, cwd=root)
    assert json.loads(output) == window
    check(names, [19, 21], 0)
    check(names, [19], 1000)

    def coarsen(factors):
        return results.probe_field(names, barrier_kbt=4, first_step=17, last_step=19,
                                   coarsen_uv=factors)

    assert window["pilotsio_probe_version"] == 1 and "coarsen_uv" not in window
    assert coarsen((1, 1)) == window
    assert subprocess.check_output(command + ["--coarsen-uv", "1", "1"], cwd=root) == output
    assert window["axes_uvw"] == ["z", "x", "y"]
    native_weights = math.fsum(math.exp(-w) for row in window["w_kbt"] for w in row)
    for fu, fv in [(1, 2), (2, 1), (2, 2), (2, 4)]:
        pooled = coarsen([fu, fv])
        nu, nv = 2 // fu, 4 // fv
        volume_ratio = fu * fv
        assert pooled["pilotsio_probe_version"] == 2 and pooled["coarsen_uv"] == [fu, fv]
        assert pooled["native_shape_uv"] == [2, 4] and pooled["shape_uv"] == [nu, nv]
        assert pooled["native_samples_per_cell"] == 32
        assert pooled["samples_per_cell"] == 32 * volume_ratio
        assert pooled["n_trials_per_cell_per_seed"] == 64 * volume_ratio
        assert isinstance(pooled["aggregation"], str) and pooled["aggregation"]
        for key in ("axes_uvw", "box_xyz_angstrom", "cutoff_angstrom", "selection", "n_selected",
                    "integration", "steps", "seeds", "reader_metadata", "index_sha256",
                    "table_sha256", "source_frames_verified"):
            assert pooled[key] == window[key], key

        # Sum the native integer rows separately for each seed across the selected steps.
        expected = [[[0] * nv for _ in range(nu)] for _ in names]
        for (name, step, u, v), (hits, _) in counts.items():
            if step in (17, 19):
                expected[names.index(name)][u // fu][v // fv] += hits
        assert pooled["n_access_per_seed"] == expected
        for grid in (pooled["h"], pooled["w_kbt"]):
            assert len(grid) == nu and all(len(row) == nv for row in grid)
        for u in range(nu):
            for v in range(nv):
                h = sum(grid[u][v] for grid in expected) / (128 * volume_ratio)
                assert pooled["h"][u][v] == h
                assert math.isclose(math.exp(-pooled["w_kbt"][u][v]),
                                    h + (1 - h) * math.exp(-4), rel_tol=1e-12)
        weights = math.fsum(math.exp(-w) for row in pooled["w_kbt"] for w in row)
        assert math.isclose(volume_ratio * weights, native_weights, rel_tol=1e-12)
    mean_w = math.fsum(w for row in window["w_kbt"] for w in row) / 8
    assert coarsen((2, 4))["w_kbt"][0][0] < mean_w - 0.01
    output = subprocess.check_output(command + ["--coarsen-uv", "1", "2"], cwd=root)
    assert json.loads(output) == coarsen((1, 2))

    def invalid(case, **overrides):
        args = dict(barrier_kbt=4, first_step=17, last_step=19)
        args.update(overrides)
        try:
            PilotsResults(results.output_dir).probe_field(names, **args)
        except ValueError:
            return
        raise AssertionError(f"accepted {case}")

    for barrier in (-1, math.inf, math.nan):
        invalid(f"barrier {barrier}", barrier_kbt=barrier)
    for first, last in [(17.0, 19), (17, 19.5), (18, 19), (17, 20), (19, 17)]:
        invalid(f"window {first}, {last}", first_step=first, last_step=last)
    for factors in (None, 2, "12", (), (2,), (1, 1, 1), (True, 1), (1, 2.0),
                    (0, 2), (2, -1), (4, 1), (1, 3)):
        invalid(f"coarsening {factors!r}", coarsen_uv=factors)
    bad = subprocess.run(command + ["--coarsen-uv", "1", "3"], cwd=root, capture_output=True)
    assert bad.returncode != 0 and not bad.stdout

    # Corrupt data after the requested window. Even dropping a whole frame
    # must fail, because the native run declares three complete frames.
    path = results.dataset_path("b")
    original = path.read_text()
    lines = original.splitlines()
    for bad_rows in [lines[:-1], lines[:-8], lines + [lines[-1]]]:
        path.write_text("\n".join(bad_rows) + "\n")
        invalid("missing or extra rows")
    for bad_row in ["21 1 3 33 32", "21 1 3 -1 32", "21 1 3 1.5 32",
                    "21 1 3 1 31", "21 1 2 1 32", "23 1 3 1 32"]:
        path.write_text("\n".join(lines[:-1] + [bad_row]) + "\n")
        invalid(bad_row)
        invalid(bad_row, coarsen_uv=(2, 4))
    path.write_text(original)

    index_path = results.index_path()
    original = index_path.read_text()
    for key, value in [("seed", "0"), ("xhi", "9"), ("cutoff", "3"), ("length_unit", None)]:
        index = json.loads(original)
        params = next(m for m in index["measures"] if m["instance"] == "b")["params"]
        if value is None:
            del params[key]
        else:
            params[key] = value
        index_path.write_text(json.dumps(index))
        invalid(key)
    index = json.loads(original)
    del index["run"]["reader_metadata"]["analysis_length_unit"]
    index_path.write_text(json.dumps(index))
    invalid("missing reader units")
    index_path.write_text(original)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilots", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory).resolve()
        check_archives(root)
        check_installed_cli(args.pilots.resolve(), root)
        check_coordination(args.pilots.resolve(), root)
        check_probe_field(args.pilots.resolve(), root)
