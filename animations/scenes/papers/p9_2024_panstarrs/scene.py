"""Original-population PS1 audit, with published and archived outcomes separate."""
from manim import DOWN, RIGHT, UP, LEFT, Create, FadeIn, FadeOut, Scene, VGroup
import p9_manim as P
from p9_manim import dataio, layout, paper, sky

CRATE = "p9-2024-panstarrs"


class PanStarrs2024(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        pop = d["population"]
        self.add(paper.scene_header(CRATE))
        m = sky.SkyMap(width=10.6, dec_range=(-75, 75), centre=(0, .45, 0))
        ecl, gal = m.reference_curves()
        prior = m.dots([p for p in pop if p["earlier_detected"]], color=P.SUBTLE)
        likely = m.dots([p for p in pop if not p["earlier_detected"] and p["p_ps1"] >= .5], color=P.TEAL)
        other = m.dots([p for p in pop if not p["earlier_detected"] and p["p_ps1"] < .5], color=P.TEAL)
        sample = layout.label(f"{len(pop)} of {d['n']:,} orbits displayed", font_size=17, color=P.SUBTLE)
        sample.next_to(m.frame, UP, buff=.15).align_to(m.frame, LEFT)
        self.play(FadeIn(m), Create(ecl), Create(gal), FadeIn(sample), run_time=.8)
        self.play(FadeIn(VGroup(prior, likely, other)), run_time=.8)
        cap = layout.say(self, "We test a simplified PS1 search on the original predicted orbits.")
        legend = m.legend([("earlier searches", P.SUBTLE), ("proxy likely", P.GREEN), ("other", P.TEAL)], font_size=17)
        self.play(likely.animate.set_color(P.GREEN), FadeIn(legend), run_time=.7)
        cap = layout.say(self, "The observing schedule is still a simplified model.", cap)
        self.play(FadeOut(VGroup(m, ecl, gal, prior, likely, other, sample, legend, cap)), run_time=.5)

        def column(label, value, color):
            return VGroup(layout.label(label, font_size=20, color=P.FG),
                          layout.label(value, font_size=32, color=color)).arrange(DOWN, buff=.28)

        rows = VGroup(
            column("our PS1 proxy", f"{100*d['ps1_total']:.2f}%", P.ORANGE),
            column("paper: linked", f"{100*d['published']['ps1_total']:.3f}%", P.TEAL),
            column("archive: PS1 flags", f"{100*d['archive_ps1_fraction']:.3f}%", P.PURPLE),
        ).arrange(RIGHT, buff=.8).move_to([0, .6, 0])
        self.play(FadeIn(rows[0]), run_time=.6)
        cap = layout.say(self, "Using the original orbits still leaves too many predicted recoveries.")
        self.play(FadeIn(rows[1:]), run_time=.6)
        cap = layout.say(self, "The paper and archive also give different recovery counts.", cap)
        self.play(FadeOut(VGroup(rows, cap)), run_time=.5)

        totals = VGroup(
            column("earlier searches + PS1 proxy", f"{100*d['cumulative']:.2f}%", P.ORANGE),
            column("paper: combined exclusion", f"{100*d['published']['cumulative']:.0f}%", P.TEAL),
        ).arrange(RIGHT, buff=1).move_to([0, .6, 0])
        self.play(FadeIn(totals), run_time=.6)
        cap = layout.say(self, "We combine our PS1 probabilities with published ZTF and DES outcomes.")
        cap = layout.say(self, "The real nightly recovery and orbit linking remain unreproduced.", cap)
        self.play(FadeOut(cap), run_time=.3)
        layout.show_takeaway(self, "The original orbits do not replace the missing observing history.")
