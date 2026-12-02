"""Run outside the source tree with pilotsio[histograms] installed."""

import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import zipfile

import numpy as np

from pilotsio.series import export_series


class SeriesTest(unittest.TestCase):
    def test_source_to_csv(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)
            archive = path / "input.zip"
            axis = "center 1, exterior 0"
            mapping = dict(fold_coordinate=axis, species_type_ids={"A": [2]})
            buf = io.BytesIO()
            np.savez(buf, steps=[0, 1, 5, 8], type_ids=[2],
                     box_lo=[[0, 0, 0]] * 4, box_L=[[3, 4, 5]] * 4,
                     fold_edges_fraction=[0, .5, 1],
                     fold_counts=[[[0, 2]], [[0, 2]], [[2, 0]], [[0, 2]]])
            with zipfile.ZipFile(archive, "w") as z:
                z.writestr("s/histogram_mapping.json", json.dumps(mapping))
                z.writestr("s/per_frame_z_histograms.npz", buf.getvalue())
            digest = hashlib.sha256(archive.read_bytes()).hexdigest()
            folded = dict(prefix="s", source_sha256=digest, parent_id="p",
                          model_id="m", protocol_id="r", dt_fs=2, species=["A"],
                          length_unit="angstrom", fold_coordinate=axis, block_size=2,
                          expected_frames=4, expected_bins=2)
            layers = dict(interface_bin=1, reverse=True, layer_names=["solid", "liquid"],
                          thickness_nm=[1, 3], cells=[1, 2], mean_mol_m3={"A": 3})
            output = path / "out.csv"
            for f, l in ((dict(folded, source_sha256="0"*64), layers),
                         (folded, dict(layers, interface_bin=2)),
                         (folded, dict(layers, blocks=[0, 2]))):
                with self.assertRaises(ValueError):
                    export_series(archive, output, folded=f, layers=l)
                self.assertFalse(output.exists())
            cfg = dict(folded=folded, layers=layers)
            receipt = export_series(archive, output, **cfg)
            with self.assertRaises(FileExistsError):
                export_series(archive, output, **cfg)
            self.assertEqual(receipt["csv_sha256"], hashlib.sha256(output.read_bytes()).hexdigest())
            with output.open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([float(r["concentration_mol_m3"]) for r in rows],
                             [12, 0, 0, 6, 2, 2])
            self.assertEqual([(r["block"], r["first_step"], r["last_step"]) for r in rows],
                             [("0", "0", "1")] * 3 + [("1", "5", "8")] * 3)
            config = path / "input.json"
            config.write_text(json.dumps(cfg))
            command = [sys.executable, "-I", "-m", "pilotsio.series", str(archive),
                       str(config), str(path / "cli.csv")]
            self.assertEqual(json.loads(subprocess.check_output(command)), receipt)
            self.assertEqual((path / "cli.csv").read_bytes(), output.read_bytes())


if __name__ == "__main__":
    unittest.main()
