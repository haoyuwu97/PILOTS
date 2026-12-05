import math
import unittest

import numpy as np

from pilotsio.paired_concentration import paired_log_contrast, paired_profile_covariance


class PairedProduct(unittest.TestCase):
    def summarize(self, x, y, **options):
        args = dict(cell_volumes=[1, 3, 1, 1], reference_cells=[0, 1],
                    sample_cells=[2, 3], concentration_unit='mol/m3',
                    volume_unit='nm3', history_id='example')
        args.update(options)
        return paired_log_contrast({'A': x, 'B': y}, **args)

    def test_disjoint_temporal_support_and_unequal_volumes(self):
        x = [[2, 4, 2, 1], [0, 4, 2, 1]]
        y = [[0, 2, 2, 1], [2, 2, 2, 1]]
        r = self.summarize(x, y)
        self.assertEqual(r['simultaneous_positive_observations'], [0, 2, 2, 2])
        self.assertEqual(r['positive_observations']['B'], [1, 2, 2, 2])
        self.assertAlmostEqual(r['reference_minus_sample'], .75 * math.log(8) - .5 * math.log(4))

    def test_zero_support_in_prior_mean_and_invalid_input(self):
        r = self.summarize([[0, 2, 3, 1]], [[1, 2, 3, 1]])
        self.assertIsNone(r['reference_minus_sample'])
        self.assertAlmostEqual(r['reference']['supported_volume_fraction'], .75)
        self.assertEqual(r['sample']['supported_cells'], 2)
        a = [[1, 1, 1, 1]]
        for b, options in [([[1, float('nan'), 1, 1]], {}), (a, dict(sample_cells=[0])),
                           (a, dict(concentration_unit="ampere")), (a, dict(volume_unit="kelvin")),
                           (a, dict(cell_volumes=[1, 0, 1, 1])), (a+a, {}), (a, dict(reference_cells=[1, 1]))]:
            with self.subTest(b=b, options=options), self.assertRaises(ValueError):
                self.summarize(a, b, **options)
        completely_empty = self.summarize([[0, 0, 0, 0]], [[0, 0, 0, 0]])
        self.assertEqual(completely_empty['sample']['supported_cells'], 0)

    def test_scale_invariance_and_subnormal_nonzero_support(self):
        a = [[1e-320, 1e-320, 1e-320, 1e-320], [0, 0, 0, 0]]
        b = [[1e308, 1e308, 1e308, 1e308], [1e308, 1e308, 1e308, 1e308]]
        self.assertAlmostEqual(self.summarize(a, b)['reference_minus_sample'], 0.)
        self.assertAlmostEqual(self.summarize([[1, 1, 1, 1]], [[2, 2, 2, 2]])['reference_minus_sample'], 0.)


class PairedProfileMoments(unittest.TestCase):
    def summarize(self, blocks, **options):
        kwargs = dict(species=('A', 'B'), cells=('left', 'right'),
                      concentration_unit='mol/m3', history_id='fluid')
        kwargs.update(options)
        return paired_profile_covariance(blocks, **kwargs)

    def rows(self, array, steps):
        return ((step, {'A': row[:2], 'B': row[2:]}) for step, row in zip(steps, array))

    def test_block_identity_on_nonuniform_observations(self):
        samples = np.array([[2, 1, 3, 0], [1, 2, 3, 0], [0, 3, 1, 2],
                            [0, 3, 3, 0], [0, 3, 2, 1]], dtype=float)
        blocks = [samples[:2], samples[2:]]
        steps = [[10, 11], [13, 17, 19]]
        out = self.summarize(self.rows(b, t) for b, t in zip(blocks, steps))
        total = np.cov(samples, rowvar=False, ddof=0)
        within = sum(len(b)*np.cov(b, rowvar=False, ddof=0) for b in blocks)/len(samples)
        np.testing.assert_allclose(out['covariance'], total, atol=1e-14)
        np.testing.assert_allclose(out['within'], within, atol=1e-14)
        np.testing.assert_allclose(out['between'], total-within, atol=1e-14)
        # Each species has fixed total stock; cross-cell terms must cancel.
        np.testing.assert_allclose(np.array(out['covariance']) @ [1, 1, 0, 0], 0, atol=1e-14)
        self.assertEqual((out['first_step'], out['last_step'], out['observation_count']), (10, 19, 5))
        self.assertEqual(out['block_count'], 2)
        flat = self.summarize([self.rows(samples, sum(steps, []))])
        self.assertNotEqual(flat['step_and_block_sha256'], out['step_and_block_sha256'])

    def test_singletons_and_large_offset(self):
        obs = np.array([[1, 4, 0, 5], [3, 2, 5, 0]]) + 1e12
        out = self.summarize([self.rows(obs[:1], [0]), self.rows(obs[1:], [1])])
        np.testing.assert_array_equal(out['within'], np.zeros((4, 4)))
        np.testing.assert_array_equal(out['between'], np.cov(obs, rowvar=False, ddof=0))

    def test_input_errors(self):
        frame = (1, {'A': [1, 2], 'B': [3, 4]})
        for blocks, kw in [([], {}), ([[]], {}), ([[frame], [frame]], {}),
                           ([[(2, {'B': [1, 2]})]], {}), ([[frame]], {'cells': ['z', 'z']}),
                           ([[(2, {'A': [1, float('nan')], 'B': [0, 2]})]], {}),
                           ([[frame]], {'species': 'AB'}), ([[frame]], {'cells': {'y', 'z'}}), ([[frame]], {'concentration_unit': 'K'}),
                           ([[(True, frame[1])]], {}), ([[frame]], {'species': ['A','A']})]:
            with self.subTest(kw=kw), self.assertRaises(ValueError):
                self.summarize(blocks, **kw)


if __name__ == '__main__':
    unittest.main()
