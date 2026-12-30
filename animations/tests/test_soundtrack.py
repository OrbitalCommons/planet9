"""Run with PYTHONPATH=animations python3 -m unittest discover -s animations/tests."""
import unittest

import numpy as np

from p9_audio import narration, score
from p9_audio.synth import SR
from p9_manim import manifest


class NarrationTests(unittest.TestCase):
    def test_every_scene_has_exactly_one_line_and_placeholders_resolve(self):
        scenes = [e["scene"] for e in manifest.running_order()]
        # Durations are not known without a render; an hour each keeps the
        # word budget out of this test.
        fatal, _ = narration.problems(scenes, [3600.0] * len(scenes))
        self.assertEqual(fatal, [])

    def test_fill_formats_values_from_the_data(self):
        data = {"papers": {"p9-x": {"frac": 0.5212, "rows": [3, 4]}}}
        self.assertEqual(narration.fill("{papers.p9-x.frac|.0%} of {papers.p9-x.rows.1|d}", data),
                         "52% of 4")
        with self.assertRaises(KeyError):
            narration.fill("{papers.p9-x.missing|.1f}", data)

    def test_budget_counts_a_placeholder_as_two_words(self):
        self.assertEqual(narration.budget(12.0), 25)
        self.assertEqual(narration.word_count("We get {a.b|.0%} of it"), 6)

    def test_lexicon_replaces_whole_words_longest_first(self):
        words = {"A U": "A-U", "Li": "Lee", "Act I": "Act one", "Act II": "Act two"}
        self.assertEqual(narration.spoken("Li, in Act II, at 700 A U. Lithium.", {}, words),
                         "Lee, in Act two, at 700 A-U. Lithium.")


class ScoreTests(unittest.TestCase):
    TIMELINE = [("P00Hook", 0.0, 6.0), ("ActCard_I", 6.0, 5.0), ("Claim_p9_x", 11.0, 5.0),
                ("X2016", 16.0, 12.0), ("Adds_p9_x", 28.0, 6.0), ("ActRecap_I", 34.0, 4.0),
                ("Scorecard", 38.0, 6.0)]

    def test_sections_open_at_act_cards_and_the_finale(self):
        parts = score.sections(self.TIMELINE, "Scorecard")
        self.assertEqual([(name, start, len(scenes)) for name, start, scenes in parts],
                         [("preface", 0.0, 1), ("I", 6.0, 5), ("finale", 38.0, 1)])
        self.assertEqual(parts[1][2][1], ("Claim_p9_x", 5.0, 5.0))

    def test_a_paper_scene_is_louder_than_its_claim_card_and_renders_the_same_twice(self):
        _, _, scenes = score.sections(self.TIMELINE, "Scorecard")[1]
        first = score.render_section("I", scenes)
        self.assertEqual(first.shape, (int(round((32.0 + score.TAIL) * SR)), 2))
        self.assertTrue(np.isfinite(first).all())

        def rms(scene):
            _, start, dur = next(s for s in scenes if s[0] == scene)
            return float(np.sqrt(np.mean(first[int(start * SR):int((start + dur) * SR)] ** 2)))

        self.assertGreater(rms("X2016"), 1.5 * rms("Claim_p9_x"))
        np.testing.assert_array_equal(first, score.render_section("I", scenes))


if __name__ == "__main__":
    unittest.main()
