"""Run with PYTHONPATH=animations python3 -m unittest discover -s animations/tests."""
import json
import os
import tempfile
import unittest
from unittest import mock

import assembler
from p9_manim import manifest


class ChapterTests(unittest.TestCase):
    def test_every_chapter_opens_at_a_scene_the_film_plays_in_order(self):
        order = [e["scene"] for e in manifest.running_order()]
        at = [order.index(c["scene"]) for c in manifest.chapters()]
        self.assertEqual(at[0], 0)
        self.assertEqual(at, sorted(set(at)))

    def test_every_act_is_a_chapter(self):
        scenes = {c["scene"] for c in manifest.chapters()}
        for act in manifest.acts():
            self.assertIn("ActCard_" + act["act"], scenes)

    def test_shortcuts_skip_the_introduction_and_reach_the_plan_and_the_odds(self):
        jumps = [c["scene"] for c in manifest.chapters() if c["shortcut"]]
        self.assertEqual(jumps, ["ActCard_I", "WhereToImage", "WhatItBuys"])

    def test_timeline_scenes_come_before_the_chapters_they_let_a_viewer_skip_to(self):
        order = manifest.running_order()
        timed = [k for k, e in enumerate(order) if e.get("timeline")]
        self.assertEqual([order[k]["scene"] for k in timed], ["Chapters"])
        first_jump = next(c["scene"] for c in manifest.chapters() if c["shortcut"])
        self.assertLess(timed[0], [e["scene"] for e in order].index(first_jump))

    def test_clock_reads_as_hours_minutes_seconds(self):
        self.assertEqual(manifest.clock(0), "0:00:00")
        self.assertEqual(manifest.clock(59.99), "0:00:59")
        self.assertEqual(manifest.clock(3725.4), "1:02:05")

    def test_metadata_lists_each_chapter_up_to_the_next(self):
        chapters = manifest.chapters()
        starts = {c["scene"]: 100.0 * k for k, c in enumerate(chapters)}
        with tempfile.TemporaryDirectory() as tmp:
            times = os.path.join(tmp, "chapters.json")
            with open(times, "w") as fh:
                json.dump({"starts": starts, "total": 100.0 * len(chapters)}, fh)
            out = os.path.join(tmp, "meta.txt")
            with mock.patch.object(manifest, "CHAPTER_TIMES", times):
                assembler.chapter_metadata(out)
            with open(out) as fh:
                text = fh.read()
        self.assertTrue(text.startswith(";FFMETADATA1\n"))
        self.assertEqual(text.count("[CHAPTER]"), len(chapters))
        self.assertIn("START=10000\nEND=20000\n", text)
        self.assertIn(f"END={10000 * len(chapters)}\n", text)


if __name__ == "__main__":
    unittest.main()
