"""Check the installed Python writer and its normal C++ CLI consumer."""

import argparse
import math
from pathlib import Path
import tempfile

from pilotsio import PilotsConfig, TrajectoryFrame, run, write_frameset


BOX = (-0.5, 1.5, 0.0, 2.0, 0.0, 2.0, 0.25, 0.1, -0.125)
METADATA = dict(length_unit="nm", step_seconds=2e-15, model_id="neutral_fixture",
                parent_id="cell1", protocol_id="translated", species={7: "mobile", 2: "matrix"},
                include_molecule_ids=True)
INITIAL = ((3, 2, 0, 0.15, 0, 0), (5, 7, 1, 0.0, 0.1, 0.0))
MOVED = ((5, 7, 1, 0.2, 0.1, 0.0), (3, 2, 0, 0.15, 0, 0))


def reused_rows(rows):
    scratch = []
    for values in rows:
        scratch[:] = values
        yield scratch


def inputs():
    yield TrajectoryFrame(-2, BOX, reused_rows(INITIAL))
    yield TrajectoryFrame(1, BOX, MOVED)


def check_writer(root):
    dest = root / "trajectory.frames"
    write_frameset(dest, inputs(), **METADATA)
    good = dest.read_bytes()
    assert b"TYPE 7 mobile\n" in good and b"columns id type mol xu yu zu\n" in good
    assert b"FRAME -2 2\n" in good and b"5 7 1 0.2 0.1 0.0\n" in good

    def reject(frames, match, **metadata):
        try:
            write_frameset(dest, frames, **{**METADATA, **metadata})
        except ValueError as exc:
            assert match in str(exc), str(exc)
        else:
            raise AssertionError(f"writer accepted invalid input for {match}")
        assert dest.read_bytes() == good
        assert not list(root.glob(".pilots-frames-*"))

    reject(inputs(), "length_unit", length_unit="unknown")
    reject(inputs(), "ASCII", model_id="foo\nbar")
    reject(inputs(), "unique", species={2: "same", 7: "same"})
    reject([], "at least one")
    reject([TrajectoryFrame(0, BOX, (INITIAL[0], INITIAL[0]))], "duplicate")
    reject([TrajectoryFrame(0, BOX, INITIAL), TrajectoryFrame(3, BOX, (MOVED[0], (3, 7, 0, 0, 0, 0)))],
           "identity")
    reject([TrajectoryFrame(0, BOX, INITIAL), TrajectoryFrame(3, BOX, (MOVED[0], (3, 2, 9, 0, 0, 0)))],
           "identity")
    reject([TrajectoryFrame(0, BOX, ((12, 6, 1, 0, 0, 0),))], "undeclared")
    reject([TrajectoryFrame(0, BOX, ((3.5, 2, 1, 0, 0, 0),))], "integer")
    reject([TrajectoryFrame(0, BOX, ((3, 2, 1, 0, float("nan"), 0),))], "finite")
    reject([TrajectoryFrame(0, BOX, INITIAL), TrajectoryFrame(0, BOX, MOVED)], "strictly")
    reject([TrajectoryFrame(0, (0, 0, 0, 1, 0, 1, 0, 0, 0), INITIAL)], "box lengths")
    reject([TrajectoryFrame(0, BOX, INITIAL)], "columns", include_molecule_ids=False)

    def interrupted():
        yield TrajectoryFrame(-2, BOX, INITIAL)
        raise RuntimeError("source became unavailable")

    try:
        write_frameset(dest, interrupted(), **METADATA)
    except RuntimeError as exc:
        assert str(exc) == "source became unavailable"
    else:
        raise AssertionError("source exception was lost")
    assert dest.read_bytes() == good and not list(root.glob(".pilots-frames-*"))
    return dest


def check_installed_run(cli, path, root):
    cfg = PilotsConfig().general(input_format="pilots_frames_v1", dt=2e-15, expected_timestep_stride=3)
    cfg.group("tracked", "species:mobile")
    cfg.measure("msd", type="msd", group="tracked", correlator="exact", lag_axis="timestep",
                frame_end=1, remove_drift=False)
    result = run(cfg, dump=path, output_dir=root / "out", workdir=root, pilots_bin=cli, omp_threads=1)
    assert result.find_measure("msd")["n_selected"] == 1
    rows = result.load_dataset_table("msd")
    assert len(rows) == 1
    values = dict(zip(result.dataset_columns("msd"), rows[0]))
    assert values["lag"] == 3 and values["count_pairs"] == 1
    assert math.isclose(values["time"], 6e-15, rel_tol=1e-13)
    # The selected atom moves by 0.2 nm = 2 angstroms along x.
    assert math.isclose(values["msd"], 4.0, rel_tol=1e-13)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilots", type=Path, required=True)
    cli = parser.parse_args().pilots.resolve()
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory).resolve()
        path = check_writer(root)
        check_installed_run(cli, path, root)
