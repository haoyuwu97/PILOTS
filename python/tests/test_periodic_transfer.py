import unittest

import numpy as np

from pilotsio.periodic_transfer import periodic_cell_averages


class PeriodicTransfer(unittest.TestCase):
    def test_seam_displacement_and_whole_periods(self):
        source = [2., 3., 5.]
        target = [-2., -.5, .5, 8.]
        # Density 9 on [2,3), then 0 on [3,5). Phase +1/2.
        # The relative source coordinate at the left boundary is 2.5.
        actual = periodic_cell_averages([9., 0.], source_edges=source, target_edges=target, phase=.5)
        np.testing.assert_allclose(actual, [6., 0., 9.*2.5/7.5])
        np.testing.assert_allclose(periodic_cell_averages([9., 0.], source_edges=source,
                                   target_edges=target, phase=.5-9.), actual)

    def test_joint_signed_irregular_cells(self):
        edges = [-1., -.25, .25, 1.]
        values = np.array([[4., 0., 6.], [-2., 3., -3.]])
        target = np.r_[-2.25, -.87, -.31, .58, 2.35, 3.75]
        got = periodic_cell_averages(values, source_edges=edges, target_edges=target, phase=-.37)
        np.testing.assert_allclose(got @ np.diff(target), 3*(values @ np.diff(edges)), rtol=1e-14, atol=1e-14)
        pieces = periodic_cell_averages(values, source_edges=edges, target_edges=edges)
        np.testing.assert_array_equal(pieces, values)
        np.testing.assert_array_equal(periodic_cell_averages([4.],source_edges=[0,1],target_edges=[-3,1000]),[4.])

    def test_narrow_cell_with_nonzero_phase(self):
        got = periodic_cell_averages([3., 2.], source_edges=[0.,1.,2.],
                                     target_edges=[0., 1e-18], phase=1.5)
        np.testing.assert_allclose(got,[2.])

    def test_reject_invalid(self):
        base = dict(values=[1., 2.],source_edges=[0,1,2],target_edges=[0,2])
        for change in [dict(values=[1.]),dict(phase=[0]),dict(phase=np.nan),dict(target_edges=[0,0]),
                       dict(values=[True,False]),dict(values=[1.,np.inf])]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                periodic_cell_averages(**(base | change))

if __name__=='__main__': unittest.main()
