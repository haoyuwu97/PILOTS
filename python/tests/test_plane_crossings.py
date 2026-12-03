import itertools
import unittest

import numpy as np
from pilotsio.plane_crossings import PlaneFrame, periodic_plane_crossings


def frame(values, *, ids=None, plane=0.0):
    z = np.asarray(values, dtype=float)
    if ids is None:
        ids = np.arange(len(z))
    return PlaneFrame(ids, z % 1, np.floor(z).astype(int), plane % 1, int(np.floor(plane)))


class PlaneTests(unittest.TestCase):
    def test_exact_integer_lattice_count(self):
        # Fractions are binary-exact so arrival/departure at band edges are tested literally.
        grid = [-1., -.5, -.25, -.125, 0., .25, .375, .5, .75, 1., 2., 3.]
        for a, b, width in itertools.product(grid, grid, [0., .125, .25, .375]):
            got = periodic_plane_crossings(frame([a]), frame([b]), half_width=width)
            sign = np.sign(b-a)
            low, high = sorted([a,b])
            n = sum(low+width < k <= high-width for k in range(-2,5))
            self.assertEqual(got.full_band.item(), sign*n)
            self.assertEqual(got.net.item(), int(np.floor(b) - np.floor(a)))

    def test_id_permutation_and_moving_plane(self):
        a=frame([.25,.75,2.5],ids=[3,9,4],plane=.125)
        b=frame([.75,2.5,.25],ids=[9,4,3],plane=.625)
        got=periodic_plane_crossings(a,b,half_width=.2)
        np.testing.assert_array_equal(got.ids,[3,9,4])
        np.testing.assert_array_equal(got.net,[-1,0,-1])
        np.testing.assert_array_equal(got.full_band,[0,0,0])
        reverse=periodic_plane_crossings(b,a,half_width=.2)
        np.testing.assert_array_equal(reverse.net[np.argsort(reverse.ids)],-got.net[np.argsort(got.ids)])

    def test_exact_images_above_float_resolution(self):
        shift = 2**60
        a=PlaneFrame([7],[.75],[shift],.25,shift)
        b=PlaneFrame([7],[.125],[shift+2],.25,shift)
        got=periodic_plane_crossings(a,b,half_width=.25)
        self.assertEqual((got.net.item(),got.full_band.item()),(1,1))
        with self.assertRaises(ValueError):
            periodic_plane_crossings(a._replace(images=[-2**63]), b._replace(images=[2**63-1]),half_width=0)

    def test_reject_invalid_or_ambiguous_inputs(self):
        a=frame([.25,.75],ids=[1,2])
        for b in [a._replace(ids=[1,1]), a._replace(ids=[1,3]), a._replace(images=None),
                  a._replace(images=[0.1,0]),a._replace(images=[0]),
                  a._replace(fractions=[0,1]),a._replace(fractions=[float("nan"),.5]),
                  a._replace(plane_fraction=1),a._replace(plane_image=.1)]:
            with self.assertRaises(ValueError):
                periodic_plane_crossings(a,b,half_width=0)
        for w in [-.1,.5,np.nan,[0]]:
            with self.assertRaises(ValueError):
                periodic_plane_crossings(a,a,half_width=w)

if __name__=="__main__":
    unittest.main()
