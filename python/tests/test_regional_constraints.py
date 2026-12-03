import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from pilotsio.profile_moments import reconstruct_region
from pilotsio.regional_constraints import reconstruct_species


class RegionalConstraintTests(unittest.TestCase):
    def test_tilt_on_nonuniform_sparse_prior(self):
        edges = np.array([-4., -3., -.25, 1., 8.])
        widths = np.diff(edges)
        center = edges[:-1] + .5 * widths
        prior = np.array([0., .25, 2., .3])
        for beta in [-7., -.6, .2, 2.]:
            target = prior * np.exp(beta * center)
            inventory = target @ widths
            centroid = np.average(center, weights=target * widths)
            fit = reconstruct_region(inventory, centroid, edges_nm=edges, prior_concentration_mol_m3=prior)
            self.assertEqual(fit[0], 0)
            np.testing.assert_allclose(fit, target, rtol=5e-10, atol=1e-13)
        for factor in [1e-240, 1., 1e240]:
            got = reconstruct_region(5., None, edges_nm=edges, prior_concentration_mol_m3=factor * prior)
            np.testing.assert_allclose(got, 5 * prior / (prior @ widths))

    def test_support_at_boundaries_and_zero_stock(self):
        args = dict(edges_nm=[0, 1, 2, 4, 6], prior_concentration_mol_m3=[0, 2, 0, 4])
        np.testing.assert_array_equal(reconstruct_region(3., 1.5, **args), [0, 3, 0, 0])
        np.testing.assert_array_equal(reconstruct_region(3., 5., **args), [0, 0, 0, 1.5])
        np.testing.assert_array_equal(reconstruct_region(0., None, **args), np.zeros(4))
        for center in [0.5, 5.25, np.inf]:
            with self.assertRaises(ValueError):
                reconstruct_region(3., center, **args)
        with self.assertRaises(ValueError):
            reconstruct_region(1., None, edges_nm=[0, 1], prior_concentration_mol_m3=[0])
        with self.assertRaises(ValueError):
            reconstruct_region(0., None, edges_nm=[0, 1], prior_concentration_mol_m3=[-1])

    def test_multi_species_and_regions(self):
        one = dict(inventory_nmol_m2=1., centroid_nm=None)
        three = dict(inventory_nmol_m2=3., centroid_nm=2.)
        rows = {"A":[one,three],"B":[one,one]}
        prior = {"B":[2,0,1],"A":[1,1,1]}
        args = dict(edges_nm=[0,1,2,3], region_edges_nm=[0,1,3],
                    prior_concentration_mol_m3=prior)
        got = reconstruct_species(rows, **args)
        np.testing.assert_allclose(got['A'], [1.,1.5,1.5])
        np.testing.assert_allclose(got['B'], [1.,0.,1.])
        for override in [dict(region_edges_nm=[0,1.75,3]), dict(region_edges_nm=[0,1,5]),
                         dict(prior_concentration_mol_m3={"A":[1,1,1]})]:
            with self.assertRaises(ValueError):
                reconstruct_species(rows, **dict(args, **override))

    def test_file_matches_profile_consumer(self):
        d=dict(schema="pilotsio.region_constraints.v1", depth_unit="nm", inventory_unit="nmol/m2",
               concentration_unit="mol/m3", prior_id="early", model_id="mdl", parent_id="par",
               protocol_id="ctx", edges_nm=[0,1,2,3], region_edges_nm=[0,3], prior_concentration_mol_m3={"Li":[2,1,3]},
               observations={"Li":[dict(inventory_nmol_m2=6.,centroid_nm=None)]})
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/"request.json"
            f.write_text(json.dumps(d))
            args=[sys.executable,"-m","pilotsio.regional_constraints",str(f)]
            out=subprocess.check_output(args+["--expected-sha256", hashlib.sha256(f.read_bytes()).hexdigest()])
            reply=json.loads(out)
            self.assertEqual(reply["prior_id"], d["prior_id"])
            np.testing.assert_allclose(reply["concentration_mol_m3"]["Li"], [2,1,3])
            f.write_bytes(out)
            parsed=json.loads(subprocess.check_output([sys.executable,"-m","pilotsio.profile_moments",str(f)]))
            self.assertAlmostEqual(parsed["observations"]["Li"][0]["inventory_nmol_m2"],6.)
            d["inventory_unit"]="mol/m2"
            f.write_text(json.dumps(d))
            self.assertNotEqual(subprocess.run(args, capture_output=True).returncode, 0)


if __name__ == "__main__":
    unittest.main()
