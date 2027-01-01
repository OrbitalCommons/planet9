"""ZTF's actual spatial-depth map is a diagnostic, not nightly recovery."""
from manim import DOWN, LEFT, RIGHT, UP, Create, FadeIn, FadeOut, Scene, VGroup
import p9_manim as P
from p9_manim import dataio, layout, paper, sky

CRATE = "p9-2021-ztf"


class Ztf2021(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        mapped = d["depth_map"]
        c = mapped["coverage"]
        pop = mapped["sample"]
        self.add(paper.scene_header(CRATE))
        m = sky.SkyMap(width=9.0, dec_range=(-90, 90), centre=(-1.6, .45, 0))
        ecl, gal = m.reference_curves()
        groups = [
            ([p for p in pop if p["class"] == "brighter_than_limit"], P.GREEN),
            ([p for p in pop if p["class"] == "fainter_than_limit"], P.TEAL),
            ([p for p in pop if p["class"] in ("missing_calibration", "no_positive_threshold")], P.ORANGE),
        ]
        dots = VGroup(*[m.dots(rows, color=P.TEAL) for rows, _ in groups])
        self.play(FadeIn(m), Create(ecl), Create(gal), run_time=.8)
        self.play(FadeIn(dots), run_time=1)
        cap = layout.say(self, f"We place the original {c['total']:,} predicted orbits on the sky.")
        sample_note = layout.label(f"{len(pop)} displayed", font_size=17, color=P.SUBTLE)
        sample_note.next_to(m.frame, UP, buff=.12).align_to(m.frame, LEFT)
        self.play(FadeIn(sample_note), run_time=.3)
        legend = m.legend([("brighter than depth", P.GREEN), ("fainter", P.TEAL), ("no threshold", P.ORANGE)], font_size=17)
        self.play(dots[0].animate.set_color(P.GREEN), dots[2].animate.set_color(P.ORANGE), FadeIn(legend), run_time=1)
        cap = layout.say(self, "Each orbit is checked against ZTF's published local depth.", cap)
        board = VGroup(
            layout.label("brighter than depth", font_size=17, color=P.FG),
            layout.label(f"{100*c['brighter_fraction']:.2f}%", font_size=30, color=P.GREEN),
            layout.label("static map check", font_size=17, color=P.SUBTLE),
        ).arrange(DOWN, buff=.18)
        board.next_to(m.frame, RIGHT, buff=.35).align_to(m.frame, UP)
        self.play(FadeIn(board), run_time=.5)
        cap = layout.say(self, "This threshold check does not tell us which orbits were linked.", cap)
        self.play(dots[0].animate.set_opacity(.3), dots[1].animate.set_opacity(1), run_time=.5)
        cap = layout.say(self, "Fainter objects can still be recovered, and blank pixels remain unknown.", cap)
        self.play(FadeOut(VGroup(m, ecl, gal, dots, sample_note, legend, board, cap)), run_time=.5)
        rows = VGroup(
            VGroup(layout.label("our reduced forecast", font_size=22, color=P.FG),
                   layout.label(f"{100*d['ztf']:.2f}%", font_size=34, color=P.ORANGE)).arrange(DOWN, buff=.25),
            VGroup(layout.label("paper: linked orbits", font_size=22, color=P.FG),
                   layout.label(f"{100*d['published_ztf']:.3f}%", font_size=34, color=P.TEAL)).arrange(DOWN, buff=.25),
        ).arrange(RIGHT, buff=1.7).move_to([0,.7,0])
        self.play(FadeIn(rows[0]), run_time=.6)
        cap = layout.say(self, "Our older forecast simplifies the observing schedule and recovery efficiency.")
        self.play(FadeIn(rows[1]), run_time=.6)
        cap = layout.say(self, "The paper follows nightly detections through orbit linking.", cap)
        self.play(FadeOut(cap), run_time=.3)
        layout.show_takeaway(self, "The nightly recovery calculation remains unreproduced.")
