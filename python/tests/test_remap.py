import hashlib
import unittest

from pilotsio.layers import _encode, project
from pilotsio.remap import remap_profile


def example():
    doc=dict(schema='pilotsio.folded_blocks.v1', source_sha256='a'*64, parent_id='liquid-A',
             model_id='salt', protocol_id='run-1', species=['pos','neg'], inventory=[4,4],
             length_unit='angstrom', dt_fs=1, fold_coordinate='normalized depth',
             fold_edges_fraction=[0,.25,.5,.75,1], block_size=1, steps=[10],
             counts=[[[1,3,0,0],[0,2,1,1]]])
    profile=project(doc,document_sha256=hashlib.sha256(_encode(doc)).hexdigest(),
                    fold_coordinate=doc['fold_coordinate'],interface_bin=2,reverse=False,
                    layer_names=['a','b'],thickness_nm=[3.,3.],cells=[2,2],
                    mean_mol_m3={'pos':2.,'neg':2.},blocks=[0,1])
    identity={k:profile[k] for k in ('parent_id','model_id','protocol_id','species')}
    return profile,identity


class RemapTests(unittest.TestCase):
    def setUp(self):
        self.profile,self.identity=example()
        self.dst={'a':[5.,5.5,6.,7.], 'b':[7.,8.,11.]}

    def run_projection(self):
        return remap_profile(self.profile,
                             profile_sha256=hashlib.sha256(_encode(self.profile)).hexdigest(),
                             expected_identity=self.identity,target_edges_nm=self.dst)

    def test_alignment_and_stretch(self):
        q=self.run_projection()
        # Region a stretches from 3 to 2 nm. pos source cell values are 2,6.
        self.assertEqual(q['concentration_mol_m3']['pos'],[3.,3.,9.,0.,0.])
        self.assertAlmostEqual(q['areal_mol_m2']['pos']['a'],12e-9,places=22)
        self.assertEqual(q['steps'],[10])
        self.assertEqual(q['z_edges_nm'],[5.,5.5,6.,7.,8.,11.])

    def test_mixed_cell(self):
        self.dst={'a':[0.,1.5,2.], 'b':[2.,5.]}
        q=self.run_projection()
        self.assertEqual(q['concentration_mol_m3']['pos'],[5.,9.,0.])
        self.assertEqual(q['concentration_mol_m3']['neg'],[2.,6.,2.])

    def test_bounds_and_provenance(self):
        for invalid in ({'a':[0,1], 'b':[2,4]}, {'a':[0,2], 'b':[1,4]},
                        {'a':[0,1,1], 'b':[1,2]}, {'b':[0,1], 'c':[1,2]}):
            with self.subTest(invalid=invalid):
                self.dst=invalid
                with self.assertRaises(ValueError):
                    self.run_projection()
        self.dst={'a':[0,1], 'b':[1,2]}
        self.identity['species']=['neg','pos']
        with self.assertRaisesRegex(ValueError, 'identity'):
            self.run_projection()
        self.identity['species']=['pos','neg']
        self.profile['length_unit']='angstrom'
        with self.assertRaisesRegex(ValueError, 'edges in nm'):
            self.run_projection()
        self.profile.pop('length_unit')
        with self.assertRaisesRegex(ValueError,'SHA-256'):
            remap_profile(self.profile,profile_sha256='f'*64,
                          expected_identity=self.identity,target_edges_nm=self.dst)

if __name__=='__main__':
    unittest.main()
