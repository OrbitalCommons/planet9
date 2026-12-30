"""The YouTube packager's timestamps and caption cues."""
import unittest

from p9_manim import manifest
from tools import youtube


class TestYoutube(unittest.TestCase):
    def test_chapter_clock(self):
        self.assertEqual(youtube.youtube_clock(0), "0:00")
        self.assertEqual(youtube.youtube_clock(159.06), "2:39")
        self.assertEqual(youtube.youtube_clock(4201.57), "1:10:01")

    def test_srt_clock(self):
        self.assertEqual(youtube.srt_clock(0.5), "00:00:00,500")
        self.assertEqual(youtube.srt_clock(7207.2649), "02:00:07,265")

    def test_cues_fit_two_lines(self):
        text = ("Somewhere past Neptune there may be a planet, several times the mass of Earth, "
                "that no human being has ever seen. That is either the discovery of the century "
                "or a very elaborate mistake.")
        parts = youtube.cues(text)
        self.assertEqual(" ".join(" ".join(p.split("\n")) for p in parts), text)
        for part in parts:
            rows = part.split("\n")
            self.assertLessEqual(len(rows), 2)
            self.assertTrue(all(len(r) <= youtube.LINE for r in rows), part)

    def test_typeset(self):
        self.assertEqual(youtube.typeset("Z T F sees Planet Nine at 500 A U."),
                         "ZTF sees Planet9 at 500 AU.")
        self.assertEqual(youtube.typeset("2014 S R 349 and 2015 B P 519"),
                         "2014 SR349 and 2015 BP519")
        self.assertEqual(youtube.typeset("Act I. A planet"), "Act I. A planet")

    def test_first_chapter_starts_the_film(self):
        # YouTube only builds chapters if the first timestamp is 0:00.
        first = manifest.chapters()[0]["scene"]
        self.assertEqual(first, manifest.running_order()[0]["scene"])

    def test_limits(self):
        self.assertLessEqual(len(youtube.TITLE), 100)
        self.assertLessEqual(len(",".join(youtube.TAGS)), 500)


if __name__ == "__main__":
    unittest.main()
