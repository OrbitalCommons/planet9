"""Physical-prior brightness calculation; historical joint coverage is ungraded."""
from manim import DOWN, UP, Create, Dot, FadeIn, FadeOut, LaggedStart, Scene, VGroup
import p9_manim as P
from p9_manim import dataio, layout, ledger, paper, sky, timing

CRATE = "p9-2016-constraints"


class Constraints2016(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        m = sky.SkyMap(width=9.0, dec_range=(-60, 60), centre=(-1.55, 0.6, 0.0))
        ecl, gal = m.reference_curves()
        key = m.legend([("ecliptic", P.ORANGE), ("galactic plane", P.PURPLE)], font_size=17)
        key.next_to(m.frame, DOWN, buff=0.65)
        self.play(FadeIn(m), Create(ecl), Create(gal), FadeIn(key), run_time=1.2)
        population = m.dots(d["population_plot"], color=P.BLUE, radius=0.035, opacity=0.65)
        count = layout.label(f"{len(d['population_plot'])} of {d['population_count']:,} draws", font_size=20, color=P.BLUE)
        count.move_to([4.85, 1.9, 0])
        q = d["aphelion_v_quantiles"]
        brightness = VGroup(
            layout.label("Aphelion brightness", font_size=19, color=P.FG),
            layout.label(f"V = {q[0]:.1f}–{q[2]:.1f}", font_size=25, color=P.BLUE),
            layout.label(f"central {d['aphelion_quantile_central_fraction']:.0%} of our prior", font_size=17, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.17).move_to([4.85, 0.6, 0])
        cap = layout.say(self, "We sample the paper's orbital and physical assumptions.", hold=False)
        self.play(FadeIn(population), FadeIn(count), FadeIn(brightness), run_time=1.6)
        timing.hold_to_read(self, cap, settle=0.2)
        cap = layout.say(self, "The sky positions use random observation times and varying albedos.", cap)
        self.play(FadeOut(population), FadeOut(count), FadeOut(brightness), run_time=0.6)

        orbit = d["orbit"]
        depth = d["wide_depth"]
        bright = [s for s in orbit if s["v_mag"] <= depth]
        faint = [s for s in orbit if s["v_mag"] > depth]
        path_b = m.dots(bright, color=P.RED, radius=0.045, opacity=0.95)
        path_f = m.dots(faint, color=P.TEAL, radius=0.045, opacity=0.95)
        diagnostic = VGroup(
            layout.label("Illustrative V limit", font_size=19, color=P.FG),
            layout.label(f"{depth:.1f} mag", font_size=25, color=P.RED),
            layout.label("No survey footprint", font_size=17, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.17).move_to([4.85, 1.6, 0])
        cap = layout.say(self, "Red marks brightness above an illustrative threshold, without sky coverage.", cap, hold=False)
        self.play(FadeIn(path_b), FadeIn(path_f), FadeIn(diagnostic), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.2)
        snaps = d["snapshots"]
        dots = VGroup(*[
            Dot(m.p(s["ra_deg"], s["dec_deg"]), radius=0.065,
                color=P.RED if s["v_mag"] <= depth else P.TEAL)
            for s in snaps])
        cap = layout.say(self, "Equal time steps bunch up near aphelion, where the planet is faintest.", cap, hold=False)
        self.play(path_b.animate.set_opacity(0.2), path_f.animate.set_opacity(0.2),
                  LaggedStart(*[FadeIn(dot) for dot in dots], lag_ratio=0.04), run_time=2.2)
        timing.hold_to_read(self, cap, settle=0.2)
        published = float(ledger.entry(CRATE)["result"]["published"])
        result = VGroup(
            layout.label(f"Paper: about {published:.0%}", font_size=21, color=P.FG),
            layout.label("joint constraints", font_size=18, color=P.SUBTLE),
            layout.label("Not reproduced", font_size=19, color=P.ORANGE),
        ).arrange(DOWN, buff=0.16).move_to([4.85, -0.6, 0])
        cap = layout.say(self, "The joint coverage also needs survey footprints and Saturn constraints.", cap, hold=False)
        self.play(FadeIn(result), run_time=0.7)
        timing.hold_to_read(self, cap, settle=0.2)
        self.play(FadeOut(cap), FadeOut(key), run_time=0.3)
        layout.show_takeaway(self, "Predicted brightness alone cannot establish where a planet has been ruled out.", settle=1.5)
