"""Synthetic checks for the optional NumPy histogram adapter."""

import hashlib
import io
import json
from pathlib import Path
import tempfile
import unittest
import zipfile

import numpy as np
from pilotsio.histograms import export_counts


class HistogramTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.source = self.root / "input.zip"
        self.mapping = '{"species_type_ids":{"a":[3],"b":[8,5]}}'
        self.data = dict(type_ids=[5, 3, 8], steps=[7, 12, 19],
                         box_lo=[[1, 1, -2]] * 3, box_L=[[4, 4, 7]] * 3,
                         fold_counts=[-999])
        raw = np.array([[0, 2, 0, 0, 0], [0, 0, 3, 0, 0], [0, 0, 0, 0, 4]])
        for i in range(3):
            self.data[f"raw_z_edges_{i}"] = [-2, 0, 1, 2, 4, 5]
            self.data[f"raw_counts_{i}"] = np.roll(raw, i, axis=1)
        self.write()

    def write(self, mapping=None, missing=None, **updates):
        arrays = dict(self.data, **updates)
        arrays.pop(missing, None)
        stream = io.BytesIO()
        np.savez(stream, **arrays)
        with zipfile.ZipFile(self.source, "w") as z:
            z.writestr("run/histogram_mapping.json", mapping or self.mapping)
            z.writestr("run/per_frame_z_histograms.npz", stream.getvalue())

    def export(self, name="out.json", **updates):
        opts = dict(source_sha256=hashlib.sha256(self.source.read_bytes()).hexdigest(),
                    species=("b", "a"), parent_id="p", model_id="m", protocol_id="c",
                    dt_fs=0.5, cells=2, expected_frames=3, length_unit="angstrom")
        opts.update(updates)
        return export_counts(self.source, "run", self.root / name, **opts)

    def test_bytes_and_counts(self):
        data = self.export().read_bytes()
        self.assertEqual(data, self.export("second.json").read_bytes())
        doc = json.loads(data)
        self.assertEqual(data, (json.dumps(doc, sort_keys=True, separators=(",", ":"))
                                + "\n").encode())
        self.assertEqual(doc["species"], ["b", "a"])
        self.assertEqual(doc["steps"], [7, 12, 19])
        self.assertEqual(doc["raw_edge_indices"], [0, 2, 5])
        self.assertEqual(doc["edges_A"], [-2, 1, 5])
        self.assertEqual(doc["counts"], [[[2, 4], [0, 3]], [[4, 2], [0, 3]],
                                         [[4, 2], [0, 3]]])
        with self.assertRaises(FileExistsError):
            self.export()
        self.assertEqual((self.root / "out.json").read_bytes(), data)

    def test_reject_declarations(self):
        for opts in [dict(expected_frames=2), dict(species=["c"]), dict(species=[]),
                     dict(species=["a", "a"]), dict(parent_id=""), dict(cells=6),
                     dict(cells=True), dict(dt_fs=float("nan")), dict(length_unit="nm"),
                     dict(source_sha256="0"*64)]:
            with self.subTest(opts=opts), self.assertRaises(ValueError):
                self.export(**opts)
            self.assertFalse((self.root / "out.json").exists())

    def test_reject_archives(self):
        raw = self.data["raw_counts_0"]
        for opts in [
            dict(mapping='{"species_type_ids":{"a":[3],"b":[5],"b":[8,5]}}'),
            dict(mapping='{"species_type_ids":{"a":[3],"b":[8,3,5]}}'),
            dict(missing="steps"), dict(missing="raw_z_edges_2"),
            dict(steps=[7, 7, 19]), dict(type_ids=[5, 3, 3]),
            dict(box_lo=[[1, 1, -2], [1, 1, -1], [1, 1, -2]]),
            dict(box_L=[[4, 4, 8]] * 3),
            dict(raw_z_edges_1=[-2, 0, 1, 2, 3, 5]),
            dict(raw_counts_0=raw.T), dict(raw_counts_0=-raw),
            dict(raw_counts_0=raw.astype(float)), dict(raw_counts_0=raw * 0),
            dict(raw_counts_1=raw + 1),
            dict(raw_counts_1=np.full(raw.shape, 2**63, dtype=np.uint64)),
        ]:
            self.write(**opts)
            with self.subTest(keys=list(opts)), self.assertRaises(ValueError):
                self.export()
            self.assertFalse((self.root / "out.json").exists())


if __name__ == "__main__":
    unittest.main()
