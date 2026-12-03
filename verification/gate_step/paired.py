"""Drive an independent paired gate experiment from a PILOTS layer series."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.special import softmax

from device import Device, p0, stock


ARMS = ("depth", "uniform", "moment", "halves", "film", "bath", "ref", "future_uniform")
SAVE = [0, 50, 200, 400, 1200, 1400, 2200]
SPECIES = ["Na", "Cl"]
LAYERS = ["film", "bath"]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def load_profiles(path, receipt):
    raw = path.read_bytes()
    record = json.loads(receipt.read_bytes())
    if "parents" in record:
        record = record["parents"][path.stem]
    if record["schema"] != "pilotsio.layer_series.v1" or digest(raw) != record["csv_sha256"]:
        raise ValueError("Series version or CSV checksum mismatch")

    folded = record["config"]["folded"]
    if (folded["species"] != SPECIES or folded["source_sha256"] != record["source_sha256"]
            or not all(folded[key] for key in ("parent_id", "model_id", "protocol_id"))
            or not np.isfinite(folded["dt_fs"]) or folded["dt_fs"] <= 0):
        raise ValueError("Species or provenance mismatch")

    layers = record["config"]["layers"]
    n = sum(layers["cells"])
    if (n not in (12, 24) or layers["cells"] != [n//2]*2
            or layers["layer_names"] != LAYERS or layers["thickness_nm"] != [12, 12]):
        raise ValueError("Reference requires 6 or 12 cells in each 12 nm layer")
    means = layers["mean_mol_m3"]
    if set(means) != set(SPECIES) or not np.allclose(list(means.values()), stock, atol=1e-12, rtol=0):
        raise ValueError("Reference requires equal fixed device-wide species stocks")
    blocks = record["blocks"]
    if blocks < 2 or blocks % 2:
        raise ValueError("Expected complete block pairs")
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8"))))
    if len(rows) != 2*n*blocks:
        raise ValueError("Incomplete profiles")
    c = np.empty((blocks, 2, n))
    steps = []
    for row, (b, s, j) in zip(rows, np.ndindex(c.shape)):
        if (int(row["block"]), row["species"], int(row["cell"])) != (b, SPECIES[s], j):
            raise ValueError("Invalid cell, species or block order")
        edges = [float(row["z_left_nm"]), float(row["z_right_nm"])]
        if (row["layer"] != LAYERS[2*j//n] or edges != [j*24/n, (j+1)*24/n]):
            raise ValueError("Invalid layer or cell boundaries")
        times = [int(row["first_step"]), int(row["last_step"])]
        if s == j == 0:
            if times[0] > times[1] or (steps and times[0] <= steps[-1][1]):
                raise ValueError("Reversed or overlapping time blocks")
            steps.append(times)
        if steps[b] != times:
            raise ValueError("Inconsistent time block")
        c[b, s, j] = float(row["concentration_mol_m3"])
    if (not np.isfinite(c).all() or c.min() < 0
            or not np.allclose(c.mean(axis=2), stock, atol=1e-12, rtol=0)):
        raise ValueError("Invalid concentration or stock")
    return c, record, steps


def compress(c, arm):
    """Preserve layer mass. The moment arm also preserves mean cell depth."""
    if arm not in ARMS:
        raise ValueError("Unknown representation")
    h = c.shape[1]//2
    z = np.linspace(-1, 1, h)
    x = c.copy().reshape(2, 2, h)
    for s, layer in np.ndindex(2, 2):
        a = x[s, layer]
        total = a.sum()
        flatten = arm in ("film", "bath") and LAYERS[layer] != arm
        if arm in ("uniform", "future_uniform") or flatten:
            a[:] = a.mean()
        elif arm == "halves":
            for v in (a[:h//2], a[h//2:]):
                v[:] = v.mean()
        elif arm == "moment" and total > 0 and max(a[0], a[-1]) < total:
            target = z @ a / total
            slope = brentq(lambda t: z @ softmax(t*z) - target,
                           -1000, 1000, xtol=1e-13)
            a[:] = softmax(z*slope)*total
            if abs((z @ a)/total - target) > 1e-10:
                raise ValueError("Depth constraint failed")
    return x.reshape(c.shape)


def simulate(c, W):
    n = c.shape[1]
    d = Device(n, W)
    y = np.r_[np.repeat(c.ravel(), n), np.full(d.H, p0), 0., 0.]
    q0 = d.read(y, 0)

    def record(t, y, gate):
        obs = d.read(y, gate, q0)
        if max(obs[k] for k in ("gauss_pCm", "kcl_pCm", "inv_mM")) > 1e-6:
            raise ValueError("Balance tolerance exceeded")
        return dict(t=t, gate=gate, step=SAVE.index(t) if t in SAVE else -1, **obs)

    prep = [2, 5, 10, 20, 35, 50, 75, 100, 150, 200]
    pulse = [2, 10, 25, 50, 100, 150, 200, 300, 500, 750, 1000]
    rows, snapshots = [record(0, y, 0)], [y]
    for t, v in zip(prep, d.integrate(y, prep, 0, 1e-7)):
        rows.append(record(t, v, 0))
        if t in SAVE:
            snapshots.append(v)
    for label, amplitude in (("pulse", 80), ("zero", 0)):
        trace, states = rows.copy(), snapshots.copy()
        y = snapshots[-1]
        for start, gate in ((200, amplitude), (1200, 0)):
            for t, y in zip(pulse, d.integrate(y, pulse, gate, 1e-7)):
                trace.append(record(start+t, y, gate))
                if start+t in SAVE:
                    states.append(y)
        yield label, trace, np.stack(states)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("series", "receipt", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--W", required=True, type=float, help="Film ion offset in thermal units")
    parser.add_argument("--arm", choices=ARMS, required=True)
    parser.add_argument("--pair", type=int, required=True, help="One-based consecutive block pair")
    args = parser.parse_args()
    c, receipt, steps = load_profiles(args.series, args.receipt)
    if not 1 <= args.pair <= len(c)//2 or not np.isfinite(args.W):
        parser.error("Pair out of range or invalid W")
    block = 2*(args.pair-1) + int(args.arm in ("ref", "future_uniform"))
    names = ("paired.py", "device.py")
    source = {s:digest(Path(__file__).with_name(s).read_bytes()) for s in names}
    meta = dict(pair=args.pair, arm=args.arm, W=args.W, block=block, steps=steps[block],
                n=c.shape[-1], series_receipt=receipt, source=source,
                numpy=np.__version__, scipy=scipy.__version__)
    meta["sample_id"] = digest(json.dumps(meta, sort_keys=True).encode())
    result = list(simulate(compress(c[block], args.arm), args.W))
    args.output.mkdir()
    for protocol, rows, states in result:
        with (args.output / (protocol+".csv")).open("w", newline="") as dst:
            writer = csv.DictWriter(dst, list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        np.savez_compressed(args.output/(protocol+".npz"), t=SAVE, y=states)
    meta["outputs"] = {p.name:digest(p.read_bytes()) for p in args.output.iterdir()}
    (args.output/"receipt.json").write_text(json.dumps(meta, sort_keys=True, indent=2)+"\n")
    print(meta["sample_id"])


if __name__ == "__main__":
    main()
