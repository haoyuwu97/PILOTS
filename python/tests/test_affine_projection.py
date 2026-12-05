import unittest

import numpy as np

from pilotsio.rectangular_transfer import RectangularGrid, rectangular_affine_projection


class AffineProjectionTest(unittest.TestCase):
    def test_signed_moments_on_each_nonuniform_block(self):
        x = np.array([53., 54., 57., 58., 61.])
        z = np.array([-4., -1., 3., 8.])
        grid = RectangularGrid(x, z, 'nm')
        blocks = RectangularGrid(x[[0, 2, 4]], z[[0, 3]], 'nm')
        values = np.array([[7., -3., 2., -4.], [1., 5., 0., -9.], [11., 4., -2., 2.]])
        source = np.stack([values, -2 * values])
        result = rectangular_affine_projection(source, grid=grid, blocks=blocks)
        xc = (x[1:] + x[:-1]) / 2
        zc = (z[1:] + z[:-1]) / 2
        area = np.outer(np.diff(z), np.diff(x))
        for ix in [slice(0, 2), slice(2, 4)]:
            for weight in [area, area * xc, area * zc[:, None]]:
                residual = np.sum((result-source)[..., ix] * weight[:, ix], axis=(-1, -2))
                np.testing.assert_allclose(residual, 0., atol=5e-12)
        self.assertGreater(np.linalg.norm(result - source), 1.)
        np.testing.assert_allclose(rectangular_affine_projection(result, grid=grid, blocks=blocks), result, atol=1e-13)

    def test_single_x_cells_and_depth_gradient(self):
        g = RectangularGrid([0, 2, 6], [0, 1, 3, 4], 'nm')
        b = RectangularGrid(g.x_edges, [0, 4], 'nm')
        expected = np.array([[2., -2.], [5., -5.], [8., -8.]])
        np.testing.assert_allclose(rectangular_affine_projection(expected, grid=g, blocks=b), expected)
        out = rectangular_affine_projection(expected, grid=g, blocks=g)
        self.assertFalse(np.shares_memory(out, expected))
        np.testing.assert_array_equal(out, expected)

    def test_bad_partition_or_field(self):
        g = RectangularGrid([0, 1, 2], [0, 1], 'nm')
        for b in [RectangularGrid([0, 1.5, 2], [0,1], 'nm'), RectangularGrid([0, 3], [0,1], 'nm'),
                  RectangularGrid([0, 1], [0,1], 'nm'), RectangularGrid([0, 2], [0,1], 'm')]:
            with self.assertRaises(ValueError):
                rectangular_affine_projection([[2, -1]], grid=g, blocks=b)
        with self.assertRaises(ValueError):
            rectangular_affine_projection([[1, float('inf')]], grid=g, blocks=g)
