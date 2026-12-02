"""Export chronological two-layer profiles from one parent in a histogram ZIP."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import tempfile
import zipfile

from .folded import export_blocks
from .histograms import _object, _require
from .layers import _encode, project


def export_series(archive, output, *, folded, layers):
    """Create a CSV of observed profiles, one per complete block. Return a receipt."""
    output = Path(output)
    if output.exists():
        raise FileExistsError(output)
    _require(set(layers) == {"interface_bin", "reverse", "layer_names", "thickness_nm",
                             "cells", "mean_mol_m3"}, "expected layer geometry and stocks")
    with tempfile.TemporaryDirectory() as tmp:
        raw = export_blocks(archive, output=Path(tmp) / "folded.json", **folded).read_bytes()
    doc = json.loads(raw)
    digest = hashlib.sha256(raw).hexdigest()
    profiles = hashlib.sha256()
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, lineterminator="\n", quoting=csv.QUOTE_NONNUMERIC)
    writer.writerow(("block", "first_step", "last_step", "species", "cell", "layer",
                     "z_left_nm", "z_right_nm", "concentration_mol_m3"))
    n = len(doc["counts"])
    for b in range(n):
        p = project(doc, document_sha256=digest, fold_coordinate=doc["fold_coordinate"],
                    blocks=[b, b + 1], **layers)
        profiles.update(_encode(p))
        z = p["z_edges_nm"]
        for s in p["species"]:
            for j, c in enumerate(p["concentration_mol_m3"][s]):
                layer = p["layer_names"][0 if j < p["cells"][0] else 1]
                writer.writerow((b, p["steps"][0], p["steps"][-1], s, j, layer,
                                 z[j], z[j + 1], c))
    data = buf.getvalue().encode("utf-8")
    receipt = dict(schema="pilotsio.layer_series.v1", source_sha256=doc["source_sha256"],
                   config=dict(folded=folded, layers=layers), inventory=doc["inventory"],
                   blocks=n, document_sha256=digest, profiles_sha256=profiles.hexdigest(),
                   csv_sha256=hashlib.sha256(data).hexdigest())
    with output.open("xb") as stream:
        stream.write(data)
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     epilog="Writes the JSON receipt to standard output.")
    for name in ("archive", "config", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    try:
        config = json.loads(args.config.read_bytes(), object_pairs_hook=_object)
        print(json.dumps(export_series(args.archive, args.output, **config), sort_keys=True))
    except (OSError, KeyError, TypeError, ValueError, OverflowError, zipfile.BadZipFile) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
