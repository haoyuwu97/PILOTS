import unittest
import numpy as np
from pilotsio.periodic_registration import match_periodic_averages
from pilotsio.periodic_transfer import periodic_cell_averages


class TestPeriodicRegistration(unittest.TestCase):
    def test_subcell_fit_on_irregular_grid_and_masked_data(self):
        edge = np.array([2., 2.25, 3.5, 4.2, 5.])
        den = np.array([[4., -1., .3, 2.], [1., 9., -1., 4.]])
        target = np.array([-.31, -.04, .4, 1.01, 1.5, 2.6, 3., 4.77])
        phase = .327123
        plane = periodic_cell_averages(den, source_edges=edge, target_edges=target, phase=phase)
        mask = np.ones_like(plane, bool)
        mask[0,0] = False
        plane[0,0] = np.nan
        fit, flip = match_periodic_averages(den, plane, source_edges=edge, target_edges=target,
                                            scales=[2.,5.], mask=mask, max_rms=.02)
        self.assertAlmostEqual(fit.best_phase, phase, places=11)
        self.assertLess(fit.min_rms,1e-12)
        self.assertTrue(any(a<phase<b for a,b in fit.feasible_intervals))
        self.assertEqual(flip.feasible_intervals, ())
        for a,b in fit.feasible_intervals:
            for boundary in [a,b]:
                pred = periodic_cell_averages(den, source_edges=edge,target_edges=target,phase=boundary)
                r=((pred-plane)/np.array([[2.],[5.]]))[mask]
                self.assertAlmostEqual(np.sqrt(np.mean(r*r)),.02,places=10)

    def test_reflection_of_nonuniform_cell_lengths(self):
        edge = np.array([1., 1.4, 2., 3.])
        den = np.array([1.,3., -2.])
        target = np.linspace(-1,2,31)
        ref = periodic_cell_averages(den[::-1],source_edges=1.+(3.-edge[::-1]),
                                     target_edges=target,phase=.731)
        a,b=match_periodic_averages(den,ref,source_edges=edge,target_edges=target,max_rms=1e-9)
        self.assertAlmostEqual(b.best_phase,.731,places=11)
        self.assertGreater(a.min_rms,.3)

    def test_wrapped_interval_and_constant_ambiguity(self):
        edge=[0.,1.,2.]
        a,b=match_periodic_averages([0.,1.],[0.,1.],source_edges=edge,target_edges=edge,max_rms=.2)
        np.testing.assert_allclose(a.feasible_intervals,[(0.,.2),(1.8,2.)])
        np.testing.assert_allclose(b.feasible_intervals,[(.8,1.2)])
        for fit in match_periodic_averages([2.,2.], [2.,2.],source_edges=edge,target_edges=edge,max_rms=0.):
            self.assertEqual(fit.feasible_intervals,((0.,2.),))

    def test_shared_phase_and_explicit_invalid_data(self):
        edge=np.arange(5)
        source=np.array([[1.,2.,0.,4.],[.2,3.,1.,2.]])
        target=np.array([source[0],np.roll(source[1],1)])
        fits=match_periodic_averages(source,target,source_edges=edge,target_edges=edge,max_rms=.001)
        self.assertTrue(all(not f.feasible_intervals for f in fits))
        for params in [{'max_rms':-1},{'max_rms':1,'scales':[1,0]},
                       {'max_rms':.1,'mask':np.zeros_like(source,bool)}, {'max_rms':1,'mask':[1,0]}]:
            with self.assertRaises(ValueError):
                match_periodic_averages(source,target,source_edges=edge,target_edges=edge,**params)
