"""Verify native LAMMPS scaled coordinates using a prescribed two-site trajectory."""
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


CONFIG = """[general]
input = sites.dump
dt = 0.125
output_dir = results
[groups]
tracer = type:1
partner = type:2
[measure.shell]
type = rdf
group = tracer
group_b = partner
dr = 0.75
r_max = 1.5
output = shell.dat
[measure.tracer_msd]
type = msd
group = tracer
correlator = exact
lag_axis = timestep
frame_end = 1
remove_drift = false
block_size = 0
output = msd.dat
"""


def frame(index, tilted, columns, constant_fields=()):
    # The origin translates by (1,-2,3) between snapshots. This makes
    # omitting the origin observable even when both sites share a translation.
    ox, oy, oz = (3 + index, -4 - 2 * index, 7 + 3 * index)
    if tilted:
        box = (f"xy xz yz pp pp pp\n{ox-1} {ox+10} 2\n"
               f"{oy} {oy+20} -1\n{oz} {oz+8} 4")
    else:
        box = f"pp pp pp\n{ox} {ox+8}\n{oy} {oy+16}\n{oz} {oz+8}"
    rows = []
    for atom_id, atom_type, offset in [(17, 1, 0), (53, 2, 0.875)]:
        s, t, u = 0.25 + 0.25 * index + offset, 0.875 + 0.25 * index, 0.875 + 0.25 * index
        ix, iy, iz = (math.floor(v) for v in (s, t, u))
        xu, yu, zu = ox + 8*s, oy + 16*t, oz + 8*u
        if tilted:
            xu += 2*t - u
            yu += 4*u
        values = dict(id=atom_id, type=atom_type, xsu=s, ysu=t, zsu=u, xs=s-ix, ys=t-iy, zs=u-iz,
                      ix=ix, iy=iy, iz=iz, xu=xu, yu=yu, zu=zu,
                      x=xu-8*ix, y=yu-16*iy, z=zu-8*iz)
        if tilted:
            values["x"] -= 2*iy - iz
            values["y"] -= 4*iz
        for field in constant_fields:
            values[field] = 0
        rows.append(" ".join(str(values[col]) for col in columns.split()))
    if index:
        rows.reverse()
    return (f"ITEM: TIMESTEP\n{20 + 4 * index}\nITEM: NUMBER OF ATOMS\n2\n"
            f"ITEM: BOX BOUNDS {box}\nITEM: ATOMS {columns}\n" + "\n".join(rows) + "\n")


def check(cli, root, name, tilted, columns, *, constant_fields=(), error=False):
    work = root / name
    work.mkdir()
    (work / "run.ini").write_text(CONFIG, encoding="ascii")
    (work / "sites.dump").write_text("".join(frame(i, tilted, "id type " + columns, constant_fields)
                                             for i in range(2)), encoding="ascii")
    proc = subprocess.run([cli, "--config", "run.ini"], cwd=work, text=True, capture_output=True,
                          env={**os.environ, "OMP_NUM_THREADS": "1"}, timeout=20)
    if error:
        assert proc.returncode and ("image" in proc.stderr.lower() or "ix" in proc.stderr.lower()), proc.stderr
        assert not (work / "results/results.json").exists()
        return
    assert proc.returncode == 0, f"{name}: {proc.stderr}"

    def data(filename):
        return [list(map(float, line.split())) for line in (work / "results" / filename).read_text().splitlines()
                if line.strip() and not line.startswith("#")]

    # The nearest image lies exactly one length unit across the x boundary.
    rdf = data("shell.dat")
    assert len(rdf) == 2 and all(row[5] == 2 for row in rdf), (name, rdf)
    assert all(math.isclose(row[4], n, abs_tol=1e-12) for row, n in zip(rdf, (0, 1))), (name, rdf)
    # Tracer displacement in the laboratory frame is (3,2,5) for the
    # rectangular cell and (3.25,3,5) for the cell with coupled y,z images.
    msd, = data("msd.dat")
    assert (msd[0], msd[1], msd[3]) == (4, 0.5, 1), (name, msd)
    assert math.isclose(msd[2], 44.5625 if tilted else 38.0, abs_tol=1e-12), (name, msd)


def main(cli):
    wrapped = "xs ys zs ix iy iz"
    unwrapped = "xsu ysu zsu"
    with tempfile.TemporaryDirectory(prefix="pilots-scaled-") as directory:
        root = Path(directory)
        for shape, tilted in (("orthogonal", False), ("tilted", True)):
            check(cli, root, shape + "_wrapped", tilted, wrapped)
            check(cli, root, shape + "_unwrapped", tilted, unwrapped)
        check(cli, root, "no_double_unwrap", True, unwrapped + " ix iy iz")
        check(cli, root, "missing_image_axis", True, "xs ys zs ix iy", error=True)
        # In an overdetermined dump the previously supported Cartesian inputs
        # keep their meaning even when additional scaled columns disagree.
        check(cli, root, "cartesian_unwrapped", True, "xu yu zu x y z ix iy iz " + unwrapped,
              constant_fields=("x", "y", "z", "xsu", "ysu", "zsu"))
        check(cli, root, "cartesian_images", True, "x y z ix iy iz " + unwrapped,
              constant_fields=("xsu", "ysu", "zsu"))


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
