import unittest

import numpy as np

from pilotsio.cell_readout import integrate_cell_response
from pilotsio.rectangular_transfer import RectangularGrid


class CellReadoutTest(unittest.TestCase):
    def setUp(self):
        self.grid = RectangularGrid([0, 1, 4], [-1, 0, 2], "nm")
        self.kw = dict(grid=self.grid, z_knots=[-0.5, 0.5, 1.5], response=[0, 2, 0],
                       x_interval=[0.25, 2.25])

    def test_nonuniform_partial_cells_and_complex_stack(self):
        # x measures 3/4, 5/4 nm. Integrating the triangle on the two z cells gives 1/4, 7/4 nm.
        density = np.array([[1., 3.], [2., -4.]])
        field = np.stack([density, density * (1.5-3j)])
        out = integrate_cell_response(field, **self.kw)
        full = .25*(.75+3*1.25) + 1.75*(2*.75-4*1.25)
        self.assertAlmostEqual(out.effective_area_m2*1e18, 4)
        np.testing.assert_allclose(out.integral_per_width*1e18, [full, full*(1.5-3j)])
        np.testing.assert_allclose(out.weighted_mean, [full/4, full*(1.5-3j)/4])

    def test_additivity_units_and_response_scaling(self):
        data = np.array([[3, 1], [2, 5]])
        out = integrate_cell_response(data, **self.kw)
        left = integrate_cell_response(data, **{**self.kw, "x_interval": [.25, 1.2]})
        right = integrate_cell_response(data, **{**self.kw, "x_interval": [1.2, 2.25]})
        self.assertAlmostEqual(out.integral_per_width*1e18,
                               (left.integral_per_width+right.integral_per_width)*1e18)
        metric = RectangularGrid(self.grid.x_edges*1e-9, self.grid.z_edges*1e-9, "m")
        scaled = integrate_cell_response(data, grid=metric, z_knots=np.array(self.kw["z_knots"])*1e-9,
                                         x_interval=np.array(self.kw["x_interval"])*1e-9,
                                         response=[0., 8., 0.])
        self.assertAlmostEqual(scaled.integral_per_width/out.integral_per_width, 4)
        self.assertAlmostEqual(scaled.weighted_mean, out.weighted_mean)
        full = integrate_cell_response(data, grid=self.grid, z_knots=[-1,2], response=[1,1])
        self.assertAlmostEqual(full.integral_per_width*1e18, 40.)

    def test_reject_invalid_geometry_field_and_response(self):
        for change in [dict(z_knots=[-2,0,1]), dict(z_knots=[0,0,1]), dict(response=[1,-2,1]),
                       dict(response=[0,0,0]), dict(response=[0.,np.inf,1.]), dict(response=[1,2]),
                       dict(x_interval=[2.1,2]), dict(x_interval=[-1,0.6]),
                       dict(grid=RectangularGrid([0,1,4],[-1,0,2],"unknown"))]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                integrate_cell_response(np.ones((2,2)), **{**self.kw, **change})
        for field in (np.ones((1,3)), np.full((2,2),np.nan)):
            with self.assertRaises(ValueError):
                integrate_cell_response(field, **self.kw)
