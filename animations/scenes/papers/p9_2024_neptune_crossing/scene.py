"""Batygin, Morbidelli, Brown & Nesvorny (2024) -- low-inclination Neptune crossers.

Long-period objects whose perihelia dip inside Neptune's orbit do not last:
Neptune scatters them away. Yet 17 are known, on nearly flat orbits. Planet
Nine keeps supplying them by walking distant perihelia inward; without it the
supply dries up. The test compares each object's perihelion with the model's
prediction at the distance it was found. Reproduced in p9-2024-neptune-crossing
at reduced scale: the sample, the simulated footprints, the per-object
percentiles and the null distribution of the statistic are the crate's own
(anim.json -> papers -> p9-2024-neptune-crossing); the paper's two statistics
are placed on that null and labelled.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    Indicate,
    Line,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, plot

CRATE = "p9-2024-neptune-crossing"
SCORE_X0, SCORE_X1 = -3.6, 5.4


def score_row(values, y, color):
    """One dot per object on a 0-1 line; equal scores stack upward."""
    line = Line([SCORE_X0, y, 0], [SCORE_X1, y, 0], color=P.MUTED, stroke_width=2)
    dots = VGroup()
    seen = []
    for v in values:
        level = sum(1 for s in seen if abs(s - v) < 0.012)
        seen.append(v)
        dots.add(Dot([SCORE_X0 + (SCORE_X1 - SCORE_X0) * v, y + 0.13 + 0.11 * level, 0],
                     radius=0.07, color=color))
    return line, dots


class NeptuneCrossing2024(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        objs = d["objects"]
        cuts = d["cuts"]
        wp, wo = d["with_p9"], d["without_p9"]
        run = d["run"]
        n = len(objs)
        self.add(paper.scene_header(CRATE))

        # 1. the sample: perihelia inside Neptune's orbit
        a_lo, a_hi, q_top = cuts["a_min_au"], 10000.0, 40.0
        pl = plot.Plot([a_lo, a_hi], [0, q_top], [100, 300, 1000, 3000, 10000],
                       np.arange(0, q_top + 1, 10), "orbit size a (AU, log scale)",
                       "closest approach to the Sun q (AU)", width=7.4, height=4.2,
                       centre=(-2.2, 0.6), x_log=True)
        q_nep = cuts["q_max_au"]
        nep = pl.hline(q_nep, P.ORANGE, stroke_width=2.5)
        nep_l = layout.label(f"Neptune's orbit, {q_nep:.0f} AU", font_size=18, color=P.ORANGE)
        nep_l.next_to(pl.p(a_hi, q_nep), UP, buff=0.14, aligned_edge=RIGHT)
        dots = VGroup(*[Dot(pl.p(o["a_au"], o["q_au"]), radius=0.08, color=P.GREEN)
                        .set_z_index(5) for o in objs])
        self.play(FadeIn(pl), Create(nep), FadeIn(nep_l), run_time=1.0)
        cap = layout.say(self, f"{n} known far-out objects dip inside Neptune's orbit.",
                         hold=False)
        self.play(FadeIn(dots, lag_ratio=0.2), run_time=2.6)
        self.wait(0.6)
        cap = layout.say(self, "Neptune soon throws such orbits out. Something must "
                         "resupply them.", cap, hold=False)
        self.play(Indicate(nep, color=P.ORANGE, scale_factor=1.0), run_time=1.4)
        self.play(Indicate(dots, color=P.GREEN, scale_factor=1.05), run_time=1.4)
        self.wait(0.6)

        # 2. the reduced simulations: with and without Planet Nine
        foot = VGroup(*[Dot(pl.p(f["a_au"], f["q_au"]), radius=0.04, color=P.TEAL)
                        .set_opacity(0.65) for f in wp["footprints"]
                        if pl.inside(f["a_au"], f["q_au"])])
        with_t = VGroup(
            layout.label("with Planet Nine", font_size=20, color=P.BLUE, weight="BOLD"),
            layout.label(f"{wp['n_crossing']} of {wp['n_footprints']:,}", font_size=26,
                         color=P.TEAL, weight="BOLD"),
            layout.label("simulated moments cross", font_size=18, color=P.TEAL),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        without_t = VGroup(
            layout.label("without Planet Nine", font_size=20, color=P.FG, weight="BOLD"),
            layout.label(f"{wo['n_crossing']} of {wo['n_footprints']:,}", font_size=26,
                         color=P.RED, weight="BOLD"),
            layout.label("cross", font_size=18, color=P.RED),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        note = VGroup(
            layout.label(f"{run['n_particles']} test orbits, {run['t_myr']:.0f} million "
                         "years;", font_size=17, color=P.SUBTLE),
            layout.label(f"Planet Nine set to {run['p9_mass_earth']:.0f} M⊕", font_size=17,
                         color=P.SUBTLE),
            layout.label("to speed up its pull", font_size=17, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.08, aligned_edge=LEFT)
        side = VGroup(with_t, without_t, note).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        side.move_to([2.3, 0.6, 0], aligned_edge=LEFT)
        cap = layout.say(self, "Simulate the far disk with Planet Nine. Orbits walk in "
                         "past Neptune.", cap, hold=False)
        self.play(FadeIn(foot, lag_ratio=0.02), FadeIn(with_t), FadeIn(note), run_time=3.4)
        self.wait(0.8)
        cap = layout.say(self, "Run the same disk without Planet Nine. Nothing crosses.",
                         cap, hold=False)
        self.play(foot.animate.set_opacity(0.0), FadeIn(without_t), run_time=1.6)
        self.wait(1.8)

        # 3. the test: where does each object sit in the model's prediction?
        y_with, y_without = 1.2, -1.9
        line_w, dots_w = score_row(wp["xi_sorted"], y_with, P.TEAL)
        line_o, dots_o = score_row(wo["xi_sorted"], y_without, P.RED)
        head = layout.label("each object's score: where its closest approach falls "
                            "in the model's range", font_size=19).move_to([0, 2.75, 0])
        ends = VGroup()
        for y in (y_with, y_without):
            ends.add(layout.label("0", font_size=18, color=P.SUBTLE)
                     .next_to([SCORE_X0, y, 0], DOWN, buff=0.15))
            ends.add(layout.label("1", font_size=18, color=P.SUBTLE)
                     .next_to([SCORE_X1, y, 0], DOWN, buff=0.15))
        zero_l = layout.label("0 = closer in than the model ever gets", font_size=17,
                              color=P.SUBTLE)
        zero_l.next_to([SCORE_X0 + 0.5, y_with, 0], DOWN, buff=0.15, aligned_edge=LEFT)
        row_w = layout.label("with Planet Nine", font_size=19, color=P.BLUE, weight="BOLD")
        row_w.move_to([-6.6, y_with + 0.15, 0], aligned_edge=LEFT)
        row_o = layout.label("without", font_size=19, color=P.FG, weight="BOLD")
        row_o.move_to([-6.6, y_without + 0.15, 0], aligned_edge=LEFT)
        p_w = layout.label(f"evenly spread: match probability {wp['ks_p']:.2f} "
                           f"(paper {d['paper']['ks_p_p9']:.2f})", font_size=18, color=P.TEAL)
        p_w.next_to([SCORE_X1, y_with, 0], DOWN, buff=0.55, aligned_edge=RIGHT)
        p_o = layout.label(f"all {wo['n_xi_zero']} at zero: match probability {wo['ks_p']:.0e}",
                           font_size=18, color=P.RED)
        p_o.next_to([SCORE_X1, y_without, 0], UP, buff=0.3, aligned_edge=RIGHT)
        self.play(FadeOut(VGroup(pl, nep, nep_l, dots, foot, side)),
                  FadeIn(head), Create(line_w), FadeIn(ends[:2]), FadeIn(zero_l),
                  FadeIn(row_w), run_time=1.0)
        cap = layout.say(self, "Score each object against the model. A good model "
                         "spreads the scores out.", cap, hold=False)
        self.play(FadeIn(dots_w, lag_ratio=0.3), run_time=2.6)
        self.play(FadeIn(p_w), run_time=0.5)
        self.wait(0.8)
        cap = layout.say(self, f"Without Planet Nine, all {wo['n_xi_zero']} pile up at zero.",
                         cap, hold=False)
        self.play(Create(line_o), FadeIn(ends[2:]), FadeIn(row_o), run_time=0.6)
        self.play(FadeIn(dots_o, lag_ratio=0.3), run_time=2.0)
        self.play(FadeIn(p_o), run_time=0.5)
        self.wait(0.8)

        # 4. the paper's statistic on the null distribution
        edges = np.array(d["null"]["edges"])
        frac = np.array(d["null"]["fraction"])
        pp = d["paper"]
        z_lo = 5.0 * np.floor(pp["zeta_free"] / 5.0)
        top = 0.04 * np.ceil(frac.max() / 0.04)
        pl2 = plot.Plot([z_lo, 0], [0, top], np.arange(z_lo, 0.1, 5),
                        np.arange(0, top + 0.001, 0.04),
                        "combined score of all objects (lower = worse match)",
                        "share of random draws", width=9.0, height=3.9, centre=(0.3, 0.65))
        bars = VGroup(*[pl2.band(edges[k], edges[k + 1], 0, f, P.SUBTLE, opacity=0.5)
                        for k, f in enumerate(frac) if f > 0 and edges[k] >= z_lo])
        m_p9 = VGroup(pl2.vline(pp["zeta_p9"], P.BLUE, stroke_width=3),
                      layout.label("paper, with Planet Nine", font_size=18, color=P.BLUE,
                                   weight="BOLD")
                      .next_to(pl2.p(pp["zeta_p9"], top), RIGHT, buff=0.9).shift(DOWN * 0.2))
        m_free = VGroup(pl2.vline(pp["zeta_free"], P.RED, y_to=0.7 * top, stroke_width=3),
                        layout.label("paper, without", font_size=18, color=P.RED,
                                     weight="BOLD")
                        .next_to(pl2.p(pp["zeta_free"], 0.7 * top), UP, buff=0.12))
        self.play(FadeOut(VGroup(head, line_w, line_o, ends, zero_l, row_w, row_o, p_w, p_o,
                                 dots_w, dots_o)), FadeIn(pl2), run_time=0.9)
        cap = layout.say(self, "Add the scores into one number. A correct model gives "
                         "this spread.", cap, hold=False)
        self.play(FadeIn(bars, lag_ratio=0.05), run_time=2.4)
        self.wait(0.8)
        sig = d["paper_zeta_free_sigma"]
        cap = layout.say(self, f"Paper: with Planet Nine it is typical. Without, "
                         f"{sig:.0f} sigma off.", cap, hold=False)
        self.play(Create(m_p9), run_time=1.2)
        self.play(Create(m_free), run_time=1.2)
        self.wait(1.4)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Neptune crossers reject a solar system without Planet Nine at "
                  f"about {sig:.0f} sigma.", settle=1.0)
