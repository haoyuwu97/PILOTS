import unittest
import numpy as np

from pilotsio.rectangular_transfer import RectangularGrid, rectangular_cell_averages


class RectangularTransferTest(unittest.TestCase):
    def test_known_mixed_sign_intersections(self):
        src = RectangularGrid([0, 1, 3], [-1, 0, 2], "nm")
        dst = RectangularGrid([0, .5, 2, 3], [-1, 1, 2], "nm")
        values = np.array([[2, -1], [8, 5]])
        actual = rectangular_cell_averages([values, -2 * values], source=src, target=dst)
        expected = np.array([[5, 3, 2], [8, 6, 5]])
        np.testing.assert_allclose(actual, [expected, -2*expected])
        np.testing.assert_allclose(np.einsum("azx,z,x->a", actual,
                                             np.diff(dst.z_edges), np.diff(dst.x_edges)), [36,-72])

    def test_area_weighted_adjoint(self):
        a = RectangularGrid([-4, -.5, 1, 2], [2, 2.1, 3], "m")
        b = RectangularGrid([-4, -3.9, 0, 2], [2, 2.5, 2.8, 3], "m")
        q = np.arange(6).reshape(2,3) - 2
        w = np.arange(9).reshape(3,3)**2 - 8
        qb = rectangular_cell_averages(q, source=a, target=b)
        wa = rectangular_cell_averages(w, source=b, target=a)
        def pair(f, g, grid):
            return np.sum(f * g * np.outer(np.diff(grid.z_edges), np.diff(grid.x_edges)))
        self.assertAlmostEqual(pair(q, wa, a), pair(qb, w, b))

    def test_input_ownership(self):
        x = np.array([0., 1., 2.])
        grid = RectangularGrid(x, [0,2], "m")
        x[1] = 0
        np.testing.assert_array_equal(grid.x_edges, [0,1,2])
        field = np.array([[1.,2.]])
        out = rectangular_cell_averages(field, source=grid, target=grid)
        out[0,0] = 0
        self.assertEqual(field[0,0], 1)

    def test_rejected_inputs(self):
        a = RectangularGrid([0,1,2], [0,3], "nm")
        for b in (RectangularGrid([0,1,2], [0,3], "m"),
                  RectangularGrid([0,1], [0,3], "nm")):
            with self.assertRaises(ValueError):
                rectangular_cell_averages([[1,2]], source=a, target=b)
        for bad in (np.ones((2,1)), [[1,np.inf]], [[True,False]]):
            with self.assertRaises(ValueError):
                rectangular_cell_averages(bad, source=a, target=a)
        for x in ([0,0.4,0.3], [1,1], [0,np.nan]):
            with self.assertRaises(ValueError):
                RectangularGrid(x, [0,1], "nm")
