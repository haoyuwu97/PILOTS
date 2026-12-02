"""Exercise a normally installed pilotsio and the installed CLI outside the source tree."""
import argparse
import math
from pathlib import Path
import shutil
import tempfile

from pilotsio import PilotsConfig, PilotsResults, run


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


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilots", type=Path, required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory).resolve()
        check_archives(root)
        check_installed_cli(args.pilots.resolve(), root)
