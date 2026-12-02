"""Manufactured unequal-thickness layers. Run after installing pilotsio."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from pilotsio.layers import project


class Projection(unittest.TestCase):
    def setUp(self):
        doc = dict(schema="pilotsio.folded_blocks.v1", parent_id="a", model_id="b",
                   protocol_id="c", source_sha256="0"*64, dt_fs=2, length_unit="angstrom",
                   fold_coordinate="center 1, exterior 0", species=["X","Y"],
                   inventory=[10,1], steps=[0,1,3], block_size=1,
                   fold_edges_fraction=[0,.2,.4,.6,.8,1],
                   counts=[[[5,0,5,0,0],[0,0,0,1,0]]] +
                          [[[1,2,3,4,0],[1,0,0,0,0]]]*2)
        raw = (json.dumps(doc, sort_keys=True, separators=(",", ":"))+"\n").encode()
        cfg = dict(document_sha256=hashlib.sha256(raw).hexdigest(),
                   fold_coordinate=doc["fold_coordinate"], interface_bin=3,
                   reverse=True, layer_names=["solid","liquid"], thickness_nm=[1,3],
                   cells=[2,2], mean_mol_m3={"X":5, "Y":1}, blocks=[1,3])
        self.inputs = doc, cfg, raw

    def test_conservative_and_cli(self):
        doc, cfg, raw = self.inputs
        p = project(doc, **cfg)
        self.assertEqual(p["steps"], [1,3])
        self.assertEqual(p["window_counts"]["X"], [2,4,6,8,0])
        self.assertEqual(p["z_edges_nm"], [0,.5,1,2.5,4])
        for x, expected in zip(p["concentration_mol_m3"]["X"], [0,16,16/3,8/3]):
            self.assertAlmostEqual(x, expected)
        for mix in [0,.3,1]:
            projected = project(doc, **dict(cfg, cells=[3,4], uniform_fraction=mix))
            x,y = (projected["concentration_mol_m3"][s] for s in ["X","Y"])
            self.assertAlmostEqual(sum(x[:3])/3, 8)
            self.assertAlmostEqual(sum(x[3:])/4, 4)
            self.assertEqual(y[:3], [0,0,0])
            self.assertAlmostEqual(sum(y[3:]) * .75, 4)
        for bad in [dict(blocks=[2,2]),dict(fold_coordinate="other"),dict(cells=[1,0]),
                    dict(mean_mol_m3={"A":1}),dict(interface_bin=0),dict(uniform_fraction=1.01),
                    dict(document_sha256="bad")]:
            with self.assertRaises(ValueError):
                project(doc, **dict(cfg, **bad))
        with tempfile.TemporaryDirectory() as td:
            a,b,c = [Path(td)/name for name in ("input.json","config.json","out.json")]
            a.write_bytes(raw)
            b.write_text(json.dumps(cfg))
            subprocess.run([sys.executable,"-I","-m","pilotsio.layers",a,b,c],check=True)
            self.assertEqual(json.loads(c.read_bytes()),p)

    def test_external_allocation(self):
        doc, cfg, raw = self.inputs
        self.assertNotIn("first_layer_fraction", project(doc, **cfg))
        for target in [{"X":0}, {"X":0, "Y":0, "Z":0}] + [
                {"X":x, "Y":0} for x in (-.1, 1.1, True, float("nan"), float("inf"))]:
            with self.assertRaises(ValueError):
                project(doc, **cfg, first_layer_fraction=target)
        cfg.update(first_layer_fraction={"X":.25, "Y":.5})
        with self.assertRaisesRegex(ValueError, "Y in solid"):
            project(doc, **cfg, uniform_fraction=1)
        with self.assertRaises(ValueError):
            project(doc, **cfg, empty_layer_policy="skip")
        cfg.update(empty_layer_policy="uniform")
        p = project(doc, **cfg)
        self.assertEqual(p["observed_first_layer_fraction"], {"X":.4, "Y":0})
        self.assertEqual(p["first_layer_fraction"], cfg["first_layer_fraction"])
        self.assertEqual(p["empty_layer_policy"], "uniform")
        self.assertEqual(p["empty_source_layers"],
                         [dict(species="Y", layer="solid", fallback_used=True)])
        self.assertEqual(p["concentration_mol_m3"]["X"][:2], [0,10])
        self.assertEqual(p["concentration_mol_m3"]["Y"][:2], [2,2])
        for mix in [0,.3,1]:
            q = project(doc, **dict(cfg, cells=[3,4], uniform_fraction=mix))
            for s, values in q["concentration_mol_m3"].items():
                total = 4 * cfg["mean_mol_m3"][s]
                self.assertAlmostEqual(sum(values[:3])/3, total*cfg["first_layer_fraction"][s])
                self.assertAlmostEqual(sum(values[:3])/3 + sum(values[3:])*.75, total)
        q = project(doc, **dict(cfg, reverse=False, first_layer_fraction={"X":0, "Y":1},
                                empty_layer_policy="error"))
        self.assertEqual(q["empty_source_layers"],
                         [dict(species="Y", layer="liquid", fallback_used=False)])
        self.assertEqual(q["concentration_mol_m3"]["X"][:2], [0,0])
        self.assertEqual(q["concentration_mol_m3"]["Y"][2:], [0,0])
        cfg.update(empty_layer_policy="interface", cells=[3,4], uniform_fraction=1)
        p = project(doc, **cfg)
        self.assertEqual(p["concentration_mol_m3"]["Y"][:3], [0,0,6])
        self.assertEqual(p["empty_source_layers"],
                         [dict(species="Y", layer="solid", fallback_used=True)])
        q = project(doc, **dict(cfg, reverse=False))
        self.assertEqual(q["concentration_mol_m3"]["Y"][3:], [8/3,0,0,0])
        with tempfile.TemporaryDirectory() as td:
            a,b,c = [Path(td)/name for name in ("input.json","config.json","out.json")]
            a.write_bytes(raw)
            b.write_text(json.dumps(cfg))
            subprocess.run([sys.executable,"-I","-m","pilotsio.layers",a,b,c],check=True)
            self.assertEqual(json.loads(c.read_bytes()),p)


if __name__ == "__main__":
    unittest.main()
