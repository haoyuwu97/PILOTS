import unittest

import numpy as np

from pilotsio.face_flux import integrate_face_flux
from pilotsio.rectangular_transfer import RectangularGrid


class FaceFluxTest(unittest.TestCase):
    def setUp(self):
        self.grid = RectangularGrid([0., 2., 5.], [-1., 0., 3.], "nm")

    def test_cut_nonuniform_face_and_orientation(self):
        field = np.array([[11., 3., 2.], [13., 5., -1.]])
        out = integrate_face_flux(field, grid=self.grid, axis="x", face_index=1,
                                  normal=-1, interval=(-0.5, 2.))
        self.assertAlmostEqual(out*1e9, -11.5)
        self.assertAlmostEqual(integrate_face_flux(field, grid=self.grid,
                              axis="x", face_index=2, normal=1)*1e9, -1.)

    def test_complex_stack_and_segment_additivity(self):
        field = np.array([[3+2j, -1j], [2., 7j], [-2j, 2.]])
        stacked = np.stack([field, -3j*field])
        kw = dict(axis="z", normal=1, face_index=2, grid=self.grid)
        full = integrate_face_flux(stacked, **kw)
        np.testing.assert_allclose(full*1e9, [6-4j, -12-18j])
        split = (integrate_face_flux(stacked, interval=[0., 3.1], **kw)
                 + integrate_face_flux(stacked, interval=[3.1, 5.], **kw))
        np.testing.assert_allclose(full, split, atol=1e-22)

    def test_mixed_boundary_inputs(self):
        field = np.ones((2,3))
        kw = dict(grid=self.grid, axis="x", face_index=0, normal=-1)
        for bad in (dict(interval=(-2., 0.)), dict(interval=(1., 1.)),
                    dict(axis="y"), dict(normal=True), dict(normal=0),
                    dict(face_index=-1), dict(face_index=3), dict(face_index=True),
                    dict(grid=RectangularGrid([0,2,5], [-1,0,3], "reduced"))):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                integrate_face_flux(field, **{**kw, **bad})
        for bad in (field.T, field*np.nan, field.astype(str)):
            with self.assertRaises(ValueError):
                integrate_face_flux(bad, **kw)
