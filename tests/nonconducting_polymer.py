"""Check the public polymer fixture against its prescribed translation."""
from collections import defaultdict
from itertools import combinations
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def check_measure(work, measure):
    steps = (0, 1, 3, 6)
    instance = measure["instance"]
    assert measure["n_selected"] == 3, "The stationary tracer entered the backbone selection"
    deltas_by_lag = defaultdict(list)
    for first, last in combinations(range(len(steps)), 2):
        delta = steps[last] - steps[first]
        lag = last - first if instance == "frame_lag" else delta
        deltas_by_lag[lag].append(delta)

    dataset, = measure["outputs"]
    expected_axis = "frame" if instance == "frame_lag" else "timestep"
    assert dataset["x_axis"] == expected_axis
    lines = (work / dataset["path"]).read_text().splitlines()
    header, = (line.removeprefix("# columns:").split() for line in lines if line.startswith("# columns:"))
    assert header == dataset["columns"], "MSD table and results index declare different columns"
    values = [line.split() for line in lines if line.strip() and not line.startswith("#")]
    assert len(values) == len(deltas_by_lag)
    for fields, (lag, deltas) in zip(values, sorted(deltas_by_lag.items())):
        assert len(fields) == len(header)
        row = dict(zip(header, fields))
        n = len(deltas)
        mean_delta = sum(deltas) / n
        expected_msd = sum(d * d for d in deltas) / n
        assert float(row["lag"]) == lag
        assert int(row["count_pairs"]) == n
        assert math.isclose(float(row["msd"]), expected_msd, rel_tol=1e-12)
        assert math.isclose(float(row["time"]), 5e-13 * mean_delta, rel_tol=1e-12)
        assert math.isclose(float(row["mean_dtimestep"]), mean_delta, rel_tol=1e-12)
        assert int(row["min_dtimestep"]) == min(deltas)
        assert int(row["max_dtimestep"]) == max(deltas)


def main(cli):
    source = Path(__file__).resolve().parents[1] / "examples" / "nonconducting_polymer"
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for name in ("msd.ini", "bonds.txt", "chain.dump"):
            shutil.copyfile(source / name, work / name)
        subprocess.run([cli, "--config", "msd.ini"], cwd=work, check=True)
        index = json.loads((work / "results" / "results.json").read_text())
        assert {m["instance"] for m in index["measures"]} == {"frame_lag", "step_lag"}
        for measure in index["measures"]:
            check_measure(work, measure)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
