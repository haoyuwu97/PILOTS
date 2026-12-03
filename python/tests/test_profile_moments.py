import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from pilotsio.profile_moments import project_profile, reconstruct_region


class RegionalProfileTests(unittest.TestCase):
    def test_nonuniform_width_prior_and_moment(self):
        edges = [-3, -2.5, 0, 1, 3, 9]
        w = np.diff(edges)
        x = np.array(edges[:-1])+.5*w
        c = np.exp(.15*x)
        for sign in [-1,1]:
            expected = c**sign
            fit = project_profile(expected,edges_nm=edges,region_edges_nm=[-3,0,9])
            np.testing.assert_allclose(fit,expected,rtol=1e-13)
            for sl in [slice(0,2),slice(2,5)]:
                m = expected[sl] * w[sl]
                centroid = (m/m.sum()) @ x[sl]
                selected = edges[:3] if sl.start==0 else edges[2:]
                got = reconstruct_region(m.sum(),centroid,edges_nm=selected)
                np.testing.assert_allclose(got,expected[sl],rtol=1e-13)
        const = project_profile(c,edges_nm=edges,region_edges_nm=[-3,0,9],retain="inventory")
        self.assertAlmostEqual(const[:2] @ w[:2], c[:2] @ w[:2])
        self.assertAlmostEqual(np.ptp(const[:2]),0.)
        self.assertAlmostEqual(np.ptp(const[2:]),0.)

    def test_mass_and_edges(self):
        c = [[0,4,0,0],[0,0,0,2]]
        args = dict(edges_nm=[0,.25,1,4,8],region_edges_nm=[0,1,8])
        np.testing.assert_allclose(project_profile(c,**args), c)
        np.testing.assert_allclose(reconstruct_region(0,None,edges_nm=[1,2,4]),0)
        self.assertEqual(reconstruct_region(2,3,edges_nm=[2,4]).tolist(),[1.])
        with self.assertRaises(ValueError):
            reconstruct_region(1,0,edges_nm=[0,1,2])
        with self.assertRaises(ValueError):
            reconstruct_region(0,.5,edges_nm=[0,1,2])
        for bad in [[0,.9,8],[.1,1,8],[0,1,9],[0,8,1]]:
            with self.assertRaises(ValueError):
                project_profile(c,edges_nm=args["edges_nm"],region_edges_nm=bad)
        with self.assertRaises(ValueError):
            project_profile([-1,0,0,1],**args)

    def test_cli_names_and_source_digest(self):
        doc=dict(schema="pilotsio.cell_profile.v1",parent_id="h",model_id="m",protocol_id="u",
                 edges_nm=[0,1,2],region_edges_nm=[0,2],depth_unit="nm",concentration_unit="mol/m3",
                 concentration_mol_m3={"X":[0,3],"Z":[0,0]})
        with TemporaryDirectory() as tmp:
            source=Path(tmp)/"example.json"
            source.write_text(json.dumps(doc))
            args=[sys.executable,"-m","pilotsio.profile_moments",str(source),"--retain","inventory"]
            result=json.loads(subprocess.check_output(args))
            self.assertEqual(result["concentration_mol_m3"]["X"],[1.5,1.5])
            self.assertIsNone(result["observations"]["Z"][0]["observed_centroid_nm"])
            self.assertEqual(result["observations"]["X"][0]["observed_centroid_nm"],1.5)
            self.assertEqual(len(result["source_sha256"]),64)
            self.assertNotEqual(subprocess.run(args+["--expected-sha256","bad"],capture_output=True).returncode,0)


if __name__ == "__main__":
    unittest.main()
