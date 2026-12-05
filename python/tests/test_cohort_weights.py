import unittest

import numpy as np

from pilotsio.cohort_weights import common_cohort_weights


class CohortWeightTests(unittest.TestCase):
    def setUp(self):
        self.masks = {"a": np.array([1, 1, 1, 0, 1, 0, 0, 1], dtype=bool),
                      "b": np.array([0, 0, 1, 1, 1, 1, 1, 0], dtype=bool)}

    def test_matches_hand_summed_overlapping_groups(self):
        r = common_cohort_weights(self.masks, [0, 4, 7], history_id="h")
        np.testing.assert_array_equal(r.support, [[3, 2], [1, 3]])
        np.testing.assert_allclose(r.block_weights, [8 / 13, 5 / 13])
        np.testing.assert_allclose(r.frame_weights[:, :4].sum(axis=1), 8 / 13)
        self.assertTrue(np.all(r.frame_weights[:, -1] == 0))
        obs = np.column_stack([np.arange(8), 7 - np.arange(8)]).astype(float)
        obs[-1] = np.nan
        means = r.means(obs)
        np.testing.assert_allclose(means[:, 0], [(8 + 20) / 13, (20 + 25) / 13])
        np.testing.assert_allclose(means.sum(axis=1), 7)

    def test_common_support_threshold_and_empty_design(self):
        r = common_cohort_weights(self.masks, [0, 4, 7], history_id="h", min_count=2)
        np.testing.assert_array_equal(r.block_weights, [1, 0])
        r = common_cohort_weights(self.masks, [0, 4, 8], history_id="h", min_count=8)
        self.assertFalse(np.any(r.frame_weights))
        with self.assertRaisesRegex(ValueError, "no common block"):
            r.means(np.ones(8))

    def test_frame_axis_and_strata_validation(self):
        for edges in ([0, 5, 4], [2, 2], [-1, 8], [0, 9], [0.5, 4.0]):
            with self.assertRaises(ValueError):
                common_cohort_weights(self.masks, edges, history_id="h")
        with self.assertRaises(ValueError):
            common_cohort_weights({"a": [True], "b": [1]}, [0, 1], history_id="h")
        r = common_cohort_weights(self.masks, [0, 8], history_id="h")
        for bad in (float("nan"), [1, 2], np.full(8, float("nan"))):
            with self.assertRaises(ValueError):
                r.means(bad)
