"""Run with python -I after installing pilotsio. These counts are synthetic."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from pilotsio.regions import reduce_counts


def fixture():
    return dict(schema="pilotsio.region_counts.v1", parent_id="p", model_id="m",
                protocol_id="run", region="left quarter", source_sha256="0"*64,
                time_unit="ps", volume_unit="nm^3", whole_volume=4, region_volume=1,
                total_counts={"a": 4, "b": 3},
                frames=[dict(step=i, time=i*.25, counts=dict(a=a, b=b))
                        for i, a, b in [(1, 0, 1), (3, 0, 2), (4, 2, 0), (6, 4, 1)]])


class TestRegions(unittest.TestCase):
    def test_pairs(self):
        spec = fixture()
        out = reduce_counts(spec, 2)
        self.assertEqual(out["steps"], [1, 3, 4, 6])
        self.assertEqual(out["times"], [.25, .75, 1., 1.5])
        full, b0, b1, s0, s1 = out["samples"]
        self.assertAlmostEqual(full["ratio"]["a"], 1.8)
        self.assertEqual(b0["ratio"]["a"], 0)
        self.assertAlmostEqual(b1["ratio"]["a"], 9)
        self.assertAlmostEqual(s0["ratio"]["b"], .6)
        self.assertEqual([s1[k] for k in ("start", "stride", "count")], [1, 2, 2])
        for key in ("a", "b"):
            self.assertAlmostEqual(s1["ratio"][key], 3)
        other = dict(spec, volume_unit="angstrom^3", whole_volume=4000, region_volume=1000)
        cell = reduce_counts(other, 2)["samples"][0]
        self.assertAlmostEqual(cell["region_mol_m3"]["a"], 1.5 / 6.02214076e-4)
        self.assertAlmostEqual(cell["region_mol_m3"]["a"], full["region_mol_m3"]["a"])

    def test_reject(self):
        for key, value in (("step", 1), ("time", .25), ("time", float("nan")),
                           ("counts", {"a": -1, "b": 0}), ("counts", {"a": 5, "b": 0}),
                           ("counts", {"a": 0, "c": 0}), ("model_id", "different")):
            spec = fixture()
            spec["frames"][1][key] = value
            with self.assertRaises(ValueError):
                reduce_counts(spec, 2)
        for patch in [dict(time_unit="steps"), dict(volume_unit="nm"), dict(region_volume=4),
                      dict(protocol_id=""), dict(schema="other"), dict(source_sha256="123")]:
            with self.assertRaises(ValueError):
                reduce_counts(dict(fixture(), **patch), 2)
        with self.assertRaisesRegex(ValueError, "gap"):
            reduce_counts(fixture(), 2, step_stride=2)
        with self.assertRaisesRegex(ValueError, "dividing"):
            reduce_counts(fixture(), 3)
        with self.assertRaisesRegex(ValueError, "empty complement"):
            reduce_counts(fixture(), 1)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as d:
            src, dest = Path(d)/"input.json", Path(d)/"output.json"
            cmd = [sys.executable, "-I", "-m", "pilotsio.regions", str(src), str(dest),
                   "--sample-size", "2"]
            src.write_text('{"frames":[],"frames":[]}')
            self.assertIn(b"duplicate key", subprocess.run(cmd, capture_output=True).stderr)
            self.assertFalse(dest.exists())
            src.write_text(json.dumps(fixture()))
            subprocess.run(cmd, check=True)
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
            self.assertEqual(json.loads(dest.read_text()), reduce_counts(fixture(), 2))


if __name__ == "__main__":
    unittest.main()
