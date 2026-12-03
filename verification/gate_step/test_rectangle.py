"""Rectangular geometry, staggered flux orientation and current-integration tests."""
import unittest
import numpy as np
from device import Device, F, p0
from stationary import BiasDevice, solve

class RectangularDevice(unittest.TestCase):
    def test_square_compatibility(self):
        a,y,v,f=solve(8,2.5,-30,80)
        _,other,_,g=solve(8,2.5,-30,80,nz=8)
        np.testing.assert_array_equal(y,other)
        for name in f: np.testing.assert_array_equal(f[name],g[name])

    def test_staggered_interface_on_odd_depth(self):
        d=BiasDevice(14,2.5,-30,nz=9,n_film=4)
        rng=np.random.default_rng(927)
        state=np.r_[rng.uniform(2.,25.,2*d.N),rng.uniform(5.,25.,d.H),0.,0.]
        q=d.read(state,80); obs=d.read(state,80,q); fields=d.fields(state,80)
        self.assertEqual((d.nx,d.nz,d.n_film),(14,9,4))
        self.assertEqual(fields['Cl_Jx'].shape,(9,15))
        self.assertEqual(fields['jez'].shape,(5,14))
        # Positive signed interfacial molar flux is into the film.
        for label in ('Na','Cl'):
            self.assertAlmostEqual(obs['J_'+label],-fields[label+'_Jz'][4].mean())
        self.assertAlmostEqual(obs['ID'],fields['jex'][:,-1].sum()*d.dz*1e-3)
        self.assertLess(obs['gauss_pCm'],1e-7)

    def test_length_sets_flux_area_and_cell_width(self):
        for length in (30., 120.):
            d=BiasDevice(12,2.5,-30,nz=8,length_nm=length)
            self.assertEqual(d.dx, length/12)
            rng=np.random.default_rng(7146)
            y=np.r_[rng.uniform(2.,25.,2*d.N), rng.uniform(5.,25.,d.H),0.,0.]
            q=d.read(y,60)
            obs=d.read(y,60,q)
            fields=d.fields(y,60)
            for sp in ('Na','Cl'):
                self.assertAlmostEqual(obs['J_'+sp],-fields[sp+'_Jz'][d.n_film].mean())
            self.assertAlmostEqual(obs['ID'], fields['jex'][:,-1].sum()*d.dz*1e-3)
            steady,_,_,_=solve(12,2.5,-30,60,nz=8,length_nm=length)
            self.assertEqual(steady.length_nm,length)
        for bad in (0.,-1.,np.inf,np.nan,True,[60.]):
            with self.assertRaises(ValueError):Device(12,2.5,length_nm=bad)

    def test_stationary_state_is_invariant(self):
        n,nz=18,10
        charge=np.broadcast_to(3*np.cos(np.arange(n)*2*np.pi/n),(nz,n))
        d,y,obs,_=solve(n,2.5,-30,80,nz=nz,fixed_charge_mol_m3=charge)
        other=d.integrate(y,[3.],80,1e-8)[0]
        np.testing.assert_allclose(other[:-2],y[:-2],atol=1e-8,rtol=0)
        self.assertLess(obs['terminal_sum_uA_m'],1e-7)
        with self.assertRaises(ValueError):BiasDevice(n,2.5,-30,nz=nz,fixed_charge_mol_m3=charge.T)
        with self.assertRaises(ValueError):Device(n,2.5,nz=7)

if __name__=='__main__':unittest.main()
