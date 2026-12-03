import hashlib
import json
import unittest

from pilotsio.sampling import select_frames


class WindowSelectionTest(unittest.TestCase):
    def setUp(self):
        self.args = dict(start=1, stop=7, budget=3, strategy="spaced",
                         parent_id="run α", source_sha256="a" * 64)
        self.steps = [5, 9, 30, 33, 39, 41, 78, 90]

    def selected(self, **changes):
        return select_frames(self.steps, **dict(self.args, **changes))

    def test_nearest_even_and_irregular_steps(self):
        row = self.selected()
        self.assertEqual(row["frame_indices"], [1, 3, 6])
        self.assertEqual(row["step_ids"], [9, 33, 78])
        self.assertEqual(self.selected(start=0, stop=8)["frame_indices"], [0, 4, 7])
        self.assertEqual(self.selected(strategy="recent")["frame_indices"], [4, 5, 6])
        for strategy in ("spaced", "recent"):
            self.assertEqual(self.selected(start=2, stop=3, budget=1, strategy=strategy)
                             ["frame_indices"], [2])
            self.assertEqual(self.selected(budget=1, strategy=strategy)["frame_indices"], [6])

    def test_identity_digest_with_unicode_parent(self):
        row = self.selected()
        identity = dict(parent_id="run α", source_sha256="a" * 64,
                        frame_indices=[1, 3, 6], step_ids=[9, 33, 78])
        payload = json.dumps(identity, sort_keys=True, separators=(",", ":"),
                             ensure_ascii=False).encode("utf-8")
        self.assertEqual(row["selection_sha256"], hashlib.sha256(payload).hexdigest())
        for key, value in [("parent_id", "run β"), ("source_sha256", "b"*64)]:
            self.assertNotEqual(row["selection_sha256"], self.selected(**{key:value})["selection_sha256"])
        self.assertEqual(self.selected(budget=6)["selection_sha256"],
                         self.selected(budget=6, strategy="recent")["selection_sha256"])

    def test_reject_invalid_budget_window_metadata_and_unordered_steps(self):
        for updates in [dict(budget=0), dict(budget=True), dict(stop=9), dict(start=-1),
                        dict(start=4, stop=4), dict(budget=7), dict(budget=2.0),
                        dict(strategy="random"), dict(parent_id=" "), dict(source_sha256="bad")]:
            with self.subTest(updates=updates), self.assertRaises(ValueError):
                self.selected(**updates)
        # These are unselected positions in the window.
        for invalid in (True, 9, 45):
            steps = list(self.steps)
            steps[2] = invalid
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                select_frames(steps, **self.args)
