"""Verify an offline frame inventory against actual EOF through the normal CLI."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


FIXTURE = Path(__file__).resolve().parents[1] / "examples" / "ionic_film"


def configuration(expected=None, frame_end=None, native=False, follow=False):
    if native:
        reader = "input = reference.dump\ndt = 2e-13"
        groups = "moving = type:3\nfixed = type:7"
    else:
        reader = "input = film.frames\ninput_format = pilots_frames_v1"
        groups = "moving = species:cation\nfixed = species:anion"
    config = f"[general]\n{reader}\noutput_dir = out\nhash_input = false\nflush_every_frames = 1\n"
    if expected is not None:
        config += f"expected_frame_count = {expected}\n"
    if follow:
        config += "follow = true\n"
    config += f"[groups]\n{groups}\n"
    for group in ("moving", "fixed"):
        config += (f"[measure.{group}]\ntype = msd\ngroup = {group}\n"
                   "correlator = exact\nlag_axis = timestep\nremove_drift = false\n"
                   f"block_size = 0\noutput = {group}.dat\n")
        if frame_end is not None:
            config += f"frame_end = {frame_end}\n"
    return config


def run(cli, case, config, error=None, partial=False):
    case.mkdir(exist_ok=True)
    for filename in ("film.frames", "reference.dump"):
        data = (FIXTURE / filename).read_bytes()
        if partial and filename == "reference.dump":
            data = data.rsplit(b"ITEM: TIMESTEP", 1)[0]
        (case / filename).write_bytes(data)
    (case / "run.ini").write_text(config, encoding="ascii")
    result = subprocess.run([cli, "--config", "run.ini"], cwd=case, capture_output=True, text=True,
                            env={**os.environ, "OMP_NUM_THREADS": "1"}, timeout=15)
    index = case / "out" / "results.json"
    if error:
        assert result.returncode != 0 and error in result.stderr, (case.name, result.stderr)
        if index.exists():
            return json.loads(index.read_text())["run"]
        return None
    assert result.returncode == 0, (case.name, result.stderr)
    return json.loads(index.read_text())["run"]


def rows(path):
    return [[float(x) for x in line.split()] for line in path.read_text().splitlines()
            if line and not line.startswith("#")]


def exercise(cli, root):
    # The portable reader cannot count frames out of band. Its successful run
    # with two implicit exact windows exercises the cached declaration.
    run(cli, root / "missing", configuration(), error="explicit frame_end")
    explicit = root / "explicit"
    result = run(cli, explicit, configuration(frame_end=2))
    assert result["expected_frame_count"] is None and result["frame_count_status"] == "not_requested"

    declared = root / "declared"
    result = run(cli, declared, configuration(expected=3))
    assert result["expected_frame_count"] == result["frames_processed"] == 3
    assert result["frame_count_status"] == "verified"
    for group, known in [("moving", [1, 4, 5]), ("fixed", [0, 0, 0])]:
        table = rows(declared / "out" / (group + ".dat"))
        assert table == rows(explicit / "out" / (group + ".dat"))
        assert [r[0] for r in table] == [5, 10, 15]
        assert all(math.isclose(r[2], value, abs_tol=1e-14) and r[3] == 1
                   for r, value in zip(table, known))

    # Range limits remain measure-specific. Inventory always covers the file.
    subset = root / "subset"
    result = run(cli, subset, configuration(expected=3, frame_end=1))
    assert result["frames_processed"] == 3 and result["frame_count_status"] == "verified"
    table = rows(subset / "out/moving.dat")
    assert len(table) == 1 and table[0][0] == 5 and math.isclose(table[0][2], 1.0)

    for declared_count in (2, 4):
        case = root / f"wrong-{declared_count}"
        result = run(cli, case, configuration(expected=declared_count), error="expected_frame_count")
        if result is not None:
            assert result["frame_count_status"] == "pending"
            assert result["frames_processed"] <= min(3, declared_count)

    run(cli, root / "zero", configuration(expected=0), error="expected_frame_count")
    # A manifest for a much larger source must fail before allocating an exact window.
    run(cli, root / "oversized", configuration(expected=10_000), error="cannot fit")
    run(cli, root / "follow", configuration(expected=3, native=True, follow=True),
        error="expected_frame_count")

    # Native implicit-window clients retain their default frame-count path.
    native = root / "native"
    result = run(cli, native, configuration(native=True))
    assert result["frames_processed"] == 3 and result["frame_count_status"] == "not_requested"
    table = rows(native / "out/moving.dat")
    assert len(table) == 3
    for r, value in zip(table, [1, 4, 5]):
        assert math.isclose(r[2], value, rel_tol=1e-12)

    # Resume from the flushed two-frame prefix when the missing frame arrives.
    # The inventory check must include frames restored from the checkpoint.
    resume = root / "resume"
    config = configuration(expected=3, native=True).replace(
        "[general]", "[general]\ncheckpoint_out = saved.bin\nresume_from = saved.bin")
    before = run(cli, resume, config, partial=True, error="expected_frame_count")
    assert before["frames_processed"] == 2 and before["frame_count_status"] == "pending"
    assert (resume / "out/saved.bin").is_file()
    after = run(cli, resume, config)
    assert after["frames_processed"] == 3 and after["frame_count_status"] == "verified"
    assert rows(resume / "out/moving.dat") == table


if __name__ == "__main__":
    with TemporaryDirectory(prefix="pilots-frame-count-") as tmp:
        exercise(Path(sys.argv[1]).resolve(), Path(tmp))
