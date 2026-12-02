"""Check named selections, physical lag units and provenance on a manufactured native dump."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


FORMAT = "input_format = lammps_metadata_v1"
METADATA = """[lammps_metadata]
units = real
timestep = 3.5
model_id = dilute-salt-v1
parent_id = cell-one
protocol_id = translation
[lammps_species]
1 = Na
2 = Cl
"""
CONFIG = f"""[general]
{FORMAT}
input = ions.dump
output_dir = out
{METADATA}[groups]
sodium = species:Na
[measure.tracer]
type = msd
group = sodium
remove_drift = false
correlator = exact
lag_axis = timestep
frame_end = 2
block_size = 0
output = msd.dat
"""


def frame(i):
    rows = [f"11 1 {2*i} 0 0", f"32 2 {5*i} 2 0"]
    if i % 2:
        rows.reverse()
    return (f"ITEM: TIMESTEP\n{10 + 5*i}\nITEM: NUMBER OF ATOMS\n2\n"
            "ITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\n"
            "ITEM: ATOMS id type xu yu zu\n" + "\n".join(rows) + "\n")


def run(cli, work, cfg, error=None):
    (work / "run.ini").write_text(cfg, encoding="ascii")
    proc = subprocess.run([cli, "--config", "run.ini"], cwd=work, text=True,
                          capture_output=True, env={**os.environ, "OMP_NUM_THREADS": "1"}, timeout=20)
    if error:
        assert proc.returncode and error.lower() in proc.stderr.lower(), (work.name, proc.stderr)
        return
    assert proc.returncode == 0, (work.name, proc.stderr)
    return json.loads((work / "out/results.json").read_text())["run"]


def check_lags(work, dt):
    rows = [list(map(float, s.split())) for s in (work / "out/msd.dat").read_text().splitlines()
            if s.strip() and not s.startswith("#")]
    # Na moves 2 angstrom each interval. Selecting Cl instead would give 25 and 100.
    assert len(rows) == 2, rows
    for row, lag, msd, origins in zip(rows, [5, 10], [4, 16], [2, 1]):
        assert (row[0], row[2], row[3]) == (lag, msd, origins), row
        assert math.isclose(row[1], lag * dt, rel_tol=1e-12), row


def main(cli, root):
    dump = "".join(frame(i) for i in range(3))

    def case(name, contents=dump):
        work = root / name
        work.mkdir()
        (work / "ions.dump").write_text(contents, encoding="ascii")
        return work

    for style, unit, dt in [("real", "fs", 3.5e-15), ("metal", "ps", 3.5e-12)]:
        work = case(style)
        cfg = CONFIG.replace("units = real", f"units = {style}")
        if style == "metal":
            # A separately rounded SI declaration can be one double above the conversion.
            explicit_seconds = math.nextafter(3.5 * 1e-12, math.inf)
            cfg = cfg.replace(FORMAT, FORMAT + f"\ndt = {explicit_seconds!r}")
        out = run(cli, work, cfg)
        assert out["dt_unit"] == "s" and math.isclose(out["dt"], dt, rel_tol=1e-15)
        md = out["reader_metadata"]
        assert md["metadata_source"] == "run_config" and md["coordinates"] == "unwrapped_cartesian"
        assert (md["source_units_style"], md["source_time_unit"], md["source_timestep"]) == (style, unit, 3.5)
        assert md["source_length_unit"] == md["analysis_length_unit"] == "angstrom"
        assert md["step_seconds"] == out["dt"]
        if style == "metal":
            assert out["dt"] != explicit_seconds
        assert (md["model_id"], md["parent_id"], md["protocol_id"]) == ("dilute-salt-v1", "cell-one", "translation")
        assert md["species"] == {"1": "Na", "2": "Cl"}
        check_lags(work, dt)

    legacy = CONFIG.replace(FORMAT, "dt = 3.5").replace(METADATA, "").replace("species:Na", "type:1")
    work = case("legacy")
    untyped = run(cli, work, legacy)
    assert untyped["dt_unit"] == "simulation_time" and untyped["reader_metadata"]["step_seconds"] is None
    assert untyped["reader_metadata"]["parent_id"] is None and untyped["reader_metadata"]["species"] == {}
    check_lags(work, 3.5)
    header = next(s for s in (work / "out/msd.dat").read_text().splitlines() if s.startswith("# dt:"))
    assert "run.dt_unit" in header and "seconds per timestep" not in header, header

    for name, old, new, error in [
        ("missing_type", "2 = Cl\n", "", "type"),
        ("duplicate_label", "2 = Cl", "2 = Na", "species"),
        ("duplicate_type_key", "2 = Cl", "2 = ghost\n2 = Cl", "duplicate"),
        ("unknown_units", "units = real", "units = lj", "units"),
        ("no_parent", "parent_id = cell-one\n", "", "parent_id"),
        ("wrong_dt", FORMAT, FORMAT + "\ndt = 3.5e-12", "dt"),
        ("mixed_format", FORMAT, "input_format = lammps\ndt = 3.5e-15", "metadata"),
        ("unknown_species", "species:Na", "species:Lithium", "species"),
    ]:
        work = case(name)
        run(cli, work, CONFIG.replace(old, new), error=error)
        assert not (work / "out/results.json").exists()

    # A result computed for the prefix belongs to both the declared model and dictionary.
    # Alter either while preserving the raw input prefix to ensure the state cannot be reused.
    work = case("resume", frame(0) + frame(1))
    cfg = CONFIG.replace(FORMAT, FORMAT + "\ncheckpoint_out = state.bin")
    run(cli, work, cfg)
    original = (work / "out/state.bin").read_bytes()
    assert original
    with (work / "ions.dump").open("a", encoding="ascii") as f:
        f.write(frame(2))
    resume = cfg.replace("checkpoint_out = state.bin", "checkpoint_out = next.bin\nresume_from = state.bin")
    for old, new in [("dilute-salt-v1", "dilute-salt-v2"), ("1 = Na\n2 = Cl", "1 = Cl\n2 = Na")]:
        run(cli, work, resume.replace(old, new), error="config")
        assert (work / "out/state.bin").read_bytes() == original and not (work / "out/next.bin").exists()
    assert run(cli, work, resume)["frames_processed"] == 3
    check_lags(work, 3.5e-15)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="pilots-native-metadata-") as directory:
        main(Path(sys.argv[1]).resolve(), Path(directory))
