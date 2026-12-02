"""Exercise the installed exporter with public, manufactured counts."""

import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest
import zipfile

import numpy as np
from pilotsio.folded import export_blocks


class FoldedTest(unittest.TestCase):
    def test_blocks(self):
        axis = "u=2*abs(s-0.5), fractional z s in [0,1], center 0, wall 1"
        mapping = {"species_type_ids": {"A": [3, 5], "B": [1]}, "fold_coordinate": axis}
        counts = np.array([[[1, 0], [0, 2], [1, 1]],
                           [[0, 1], [1, 1], [0, 2]]] * 2)
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder) / "archive.zip"
            output = Path(folder) / "blocks.json"

            def write(a):
                stream = io.BytesIO()
                np.savez(stream, steps=[0, 2, 5, 7], type_ids=[5, 1, 3],
                         box_lo=[[0, 0, 0]] * 4, box_L=[[6, 5, 4]] * 4,
                         fold_edges_fraction=[0, .5, 1], fold_counts=a)
                with zipfile.ZipFile(source, "w") as z:
                    z.writestr("s/histogram_mapping.json", json.dumps(mapping))
                    z.writestr("s/per_frame_z_histograms.npz", stream.getvalue())
                return hashlib.sha256(source.read_bytes()).hexdigest()

            params = dict(source_sha256=write(counts), species=["B", "A"], parent_id="p",
                          model_id="m", protocol_id="r", dt_fs=2, length_unit="angstrom",
                          fold_coordinate=axis, block_size=2, expected_frames=4, expected_bins=2)
            for bad in (dict(block_size=3), dict(fold_coordinate="reversed"),
                        dict(expected_bins=1), dict(species=["A", "A"])):
                with self.assertRaises(ValueError):
                    export_blocks(source, "s", output, **dict(params, **bad))
            obj = json.loads(export_blocks(source, "s", output, **params).read_bytes())
            self.assertEqual(obj["counts"], [[[1, 3], [2, 4]]] * 2)
            self.assertEqual(obj["box_volume_A3"], 120)
            self.assertEqual(obj["steps"], [0, 2, 5, 7])
            counts[1, 0, 0] += 1
            params["source_sha256"] = write(counts)
            with self.assertRaisesRegex(ValueError, "inventory"):
                export_blocks(source, "s", Path(folder) / "invalid", **params)


if __name__ == "__main__":
    unittest.main()
