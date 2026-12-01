"""Check the cylindrical profile's cell contract through the installed CLI."""
import math
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def frame(step, bounds):
    return (f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n2\n"
            f"ITEM: BOX BOUNDS {bounds}\nITEM: ATOMS id type xu yu zu\n"
            "1 1 5 5 1\n2 1 6.5 5 9\n")


def main(cli):
    orthogonal = "pp pp pp\n0 10\n0 10\n0 10"
    zero_tilt = "xy xz yz pp pp pp\n0 10 0\n0 10 0\n0 10 0"
    tilted = "xy xz yz pp pp pp\n0 13 3\n0 10 0\n0 10 0"
    config = """[general]
input = particles.dump
output_dir = ./out
dt = 1
[groups]
all = type:*
[measure.radial]
enabled = true
type = cylindrical_profile
group = all
axis = z
mode = number
n_bins = 2
r_max = 2
output = shells.dat
"""
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)

        def run(name, dump, *options, settings="", error=None):
            work = root / name
            work.mkdir()
            (work / "particles.dump").write_text(dump, encoding="ascii")
            (work / "run.ini").write_text(config + settings, encoding="ascii")
            result = subprocess.run([cli, "--config", "run.ini", *options],
                                    cwd=work, capture_output=True, text=True)
            if error is None:
                assert result.returncode == 0, result.stderr
                index = json.loads((work / "out/results.json").read_text())
                assert index["measures"][0]["params"]["cell_geometry"] == "orthorhombic"
                rows = [[float(x) for x in line.split()] for line in
                        (work / "out/shells.dat").read_text().splitlines()
                        if line and not line.startswith("#")]
                assert len(rows) == 2
                for i, row in enumerate(rows):
                    assert row[0:3] == [i, i + 0.5, 1.0], rows
                    assert math.isclose(row[3], 1.0 / ((2*i+1) * math.pi * 10),
                                        rel_tol=1e-12), row
                    assert row[4] == 1.0
            else:
                assert result.returncode != 0 and error in result.stderr, result.stderr

        for name, box in (("ortho", orthogonal), ("zero-tilt", zero_tilt)):
            run(name, frame(0, box))
        message = "cylindrical_profile requires an orthorhombic cell; nonzero tilt at timestep "
        run("dry-run", frame(0, tilted), "--validate-config", error=message + "0")
        run("changing-cell", frame(0, orthogonal) + frame(1, tilted), error=message + "1")
        run("skip-unselected", frame(0, tilted) + frame(1, orthogonal), settings="frame_start = 1\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
