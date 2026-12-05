import math
import unittest

from pilotsio.paired_concentration import paired_log_contrast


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


if __name__ == '__main__':
    unittest.main()
