import unittest

import numpy as np
from pilotsio.moments import reconstruct, summarize


class DepthMoments(unittest.TestCase):
    def test_round_trip(self):
        for a in ([0], [7], [3,0,0], [0,0,3], [1,1,1], [1,2,4], [4,2,1]):
            m = summarize(a, width_nm=9)
            np.testing.assert_allclose(reconstruct(*m, cells=len(a), width_nm=9), a)

    def test_sparse_and_reflection(self):
        x = [0., 5., 0., .5]
        m = summarize(x, width_nm=8)
        np.testing.assert_allclose(m, [5.5, 18.5/5.5])
        y = reconstruct(*m, cells=8, width_nm=8)
        self.assertTrue(np.all(y > 0))
        np.testing.assert_allclose(summarize(y, width_nm=8), m)
        np.testing.assert_allclose(y[::-1], reconstruct(m[0], 8-m[1], cells=8, width_nm=8))
        np.testing.assert_allclose(np.diff(np.log(y), n=2), 0, atol=1e-14)

    def test_bad_support(self):
        for a in ([], [np.inf], [1,-1], [1j], [[1]]):
            with self.assertRaises(ValueError):
                summarize(a, width_nm=8)
        for total, depth, n, w in (
            (0,0,2,2), (1,None,2,2), (1,0,2,2), (1,2,2,2), (1,1,2,0),
            (-1,1,2,2), (1,np.nan,2,2), (1,1,2.2,2), (1,1,True,2),
        ):
            with self.assertRaises(ValueError):
                reconstruct(total, depth, cells=n, width_nm=w)
