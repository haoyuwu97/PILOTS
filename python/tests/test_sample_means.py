import unittest

import numpy as np

from pilotsio.sampling import select_frame_indices, select_frames
from pilotsio.sample_means import mean_selected_frames


class TestSelectedMeans(unittest.TestCase):
    def setUp(self):
        self.steps = [3, 10, 11, 15, 28, 71, 88]
        self.source = dict(parent_id="liquid-π", source_sha256="f"*64)
        self.values = np.arange(7*6, dtype=float).reshape(7, 2, 3)-12
        self.a = select_frames(self.steps, start=1, stop=6, budget=3, strategy="spaced", **self.source)
        self.b = select_frames(self.steps, start=0, stop=5, budget=3, strategy="recent", **self.source)

    def test_one_pass_overlap_and_stop(self):
        visited = []
        def readings():
            for i, (step, value) in enumerate(zip(self.steps, self.values)):
                if i >= 6:
                    self.fail("read beyond the final selected frame")
                visited.append(i)
                yield step, value
        result = mean_selected_frames(readings(), (s for s in [self.a, self.b, self.a]), **self.source)
        expected = [self.values[s["frame_indices"]].mean(axis=0) for s in [self.a, self.b, self.a]]
        np.testing.assert_allclose(result, expected, atol=1e-14)
        self.assertEqual(visited, list(range(6)))

    def test_invalid_receipt(self):
        for updates in [dict(parent_id="other"), dict(source_sha256="a"*64),
                        dict(frame_indices=[0, 3, 5]), dict(step_ids=[10, 15, 68]),
                        dict(selection_sha256="a"*64), dict(budget=2), dict(window_stop=7),
                        dict(schema="old"), dict(strategy="random"), dict(frame_indices=None)]:
            with self.subTest(updates=updates), self.assertRaises(ValueError):
                mean_selected_frames([], [dict(self.a, **updates)], **self.source)
        with self.assertRaises(ValueError):
            mean_selected_frames([], [], **self.source)

    def test_stream_mismatch(self):
        valid = list(zip(self.steps, self.values))
        for broken in [valid[:5], valid[:2]+[(10, self.values[2])]+valid[3:],
                       valid[:3]+[(16, self.values[3])]+valid[4:],
                       valid[:3]+[(15, 3)]+valid[4:], valid[:3]+[(15, [np.nan])]+valid[4:]]:
            with self.assertRaises(ValueError):
                mean_selected_frames(broken, [self.a], **self.source)

    def test_explicit_indices(self):
        custom = select_frame_indices(self.steps, start=1, stop=6, frame_indices=[1, 2, 4], **self.source)
        self.assertEqual(custom["step_ids"], [10, 11, 28])
        actual = mean_selected_frames(zip(self.steps, self.values), [custom, self.a], **self.source)
        np.testing.assert_allclose(actual[0], self.values[[1, 2, 4]].mean(axis=0), atol=1e-14)
        for indices in ([], [0, 1], [2, 6], [1, 2, 2], [1, 4, 3], [1.5, 2], [True]):
            with self.subTest(indices=indices), self.assertRaises(ValueError):
                select_frame_indices(self.steps, start=1, stop=6, frame_indices=indices, **self.source)
        forged = dict(custom, window_start=2)
        with self.assertRaises(ValueError):
            mean_selected_frames([], [forged], **self.source)

    def test_scalar(self):
        result = mean_selected_frames(zip(self.steps, range(7)), [self.a, self.b], **self.source)
        np.testing.assert_allclose(result, [3, 3])


if __name__ == "__main__":
    unittest.main()
