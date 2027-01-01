"""Oldroyd & Trujillo (2021) -- the perihelion gap at 50-65 AU.

Plot the distant, eccentric orbits by perihelion and a lane between 50 and
65 AU is nearly empty. A single smooth population rarely leaves such a lane;
two populations -- Neptune-coupled extreme TNOs below, detached inner Oort
cloud objects above -- do, and a distant planet that cycles perihelia through
the lane quickly keeps it thin. Reproduced in p9-2021-perihelion-gap: the
sample, the smooth-population expectation and the Monte Carlo odds are the
crate's own (anim.json -> papers -> p9-2021-perihelion-gap); the paper's
predicted share of objects in the gap, and the perihelion range it is measured
against, are labelled as the paper's.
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
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, plot

CRATE = "p9-2021-perihelion-gap"


def bars_of(pl, edges, counts):
    return VGroup(*[pl.band(edges[k], edges[k + 1], 0, c, P.GREEN, opacity=0.7)
                    for k, c in enumerate(counts) if c > 0])


def odds_block(p):
    return VGroup(
        layout.label(f"{100 * p:.0f}%", font_size=36, color=P.RED, weight="BOLD"),
        layout.label("of smooth populations", font_size=18, color=P.RED),
        layout.label("leave the gap this empty", font_size=18, color=P.RED),
    ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)


class PerihelionGap2021(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        g_lo, g_hi = d["gap_au"]
        objs = d["objects"]
        pe, today = d["paper_epoch"], d["today"]
        edges = np.array(pe["edges"])
        q_lo, q_hi = float(edges[0]), float(edges[-1])
        self.add(paper.scene_header(CRATE))

        # 1. the sample, and the empty lane
        old = [o for o in objs if not o["post_paper"]]
        new = [o for o in objs if o["post_paper"]]
        a_lo, a_hi = 120.0, 3500.0
        pl = plot.Plot([a_lo, a_hi], [q_lo, q_hi], [150, 300, 1000, 3000],
                       np.arange(q_lo, q_hi + 1, 10), "orbit size a (AU, log scale)",
                       "closest approach to the Sun q (AU)", width=7.6, height=4.3,
                       centre=(-1.9, 0.6), x_log=True)
        dots = VGroup(*[Dot(pl.p(o["a_au"], o["q_au"]), radius=0.08, color=P.GREEN)
                        for o in sorted(old, key=lambda o: o["q_au"])])
        band = pl.band(a_lo, a_hi, g_lo, g_hi, P.RED, opacity=0.16)
        band_l = layout.label(f"the gap: {g_lo:.0f} to {g_hi:.0f} AU", font_size=19,
                              color=P.RED, weight="BOLD")
        band_l.next_to(pl.p(a_hi, (g_lo + g_hi) / 2), RIGHT, buff=0.25)
        low_l = VGroup(
            layout.label("below: Neptune", font_size=18, color=P.GREEN),
            layout.label("still tugs these", font_size=18, color=P.GREEN),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        low_l.next_to(pl.p(a_hi, (q_lo + g_lo) / 2), RIGHT, buff=0.25)
        high_l = VGroup(
            layout.label("above: cut loose", font_size=18, color=P.GREEN),
            layout.label("from Neptune", font_size=18, color=P.GREEN),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        high_l.next_to(pl.p(a_hi, (g_hi + q_hi) / 2), RIGHT, buff=0.25)
        self.play(FadeIn(pl), run_time=0.8)
        cap = layout.say(self, f"Our {len(old)} reference orbits before RR205, by closest "
                         "approach to the Sun.", hold=False)
        self.play(FadeIn(dots, lag_ratio=0.25), run_time=3.2)
        self.wait(0.6)
        cap = layout.say(self, "Many sit low and a few sit high. Between them: "
                         "almost nothing.", cap, hold=False)
        self.play(FadeIn(low_l), run_time=0.6)
        self.play(FadeIn(high_l), run_time=0.6)
        self.play(FadeIn(band), FadeIn(band_l), run_time=0.8)
        self.wait(1.6)

        # 2. could one smooth population do that?
        counts = np.array(pe["counts"], dtype=float)
        counts_now = np.array(today["counts"], dtype=float)
        expect = np.array(pe["null_expected"])
        top = 2.0 * np.ceil(max(counts.max(), expect.max()) / 2.0)
        pl2 = plot.Plot([q_lo, q_hi], [0, top], np.arange(q_lo, q_hi + 1, 10),
                        np.arange(0, top + 1, 2), "closest approach to the Sun q (AU)",
                        f"objects per {edges[1] - edges[0]:.0f} AU", width=7.0, height=4.2,
                        centre=(-2.5, 0.55))
        band2 = pl2.band(g_lo, g_hi, 0, top, P.RED, opacity=0.16)
        bars = bars_of(pl2, edges, counts)
        smooth = pl2.curve(np.repeat(edges, 2)[1:-1], np.repeat(expect, 2), P.TEAL,
                           stroke_width=3.5)
        exp_gap = float(sum(e for e, lo in zip(expect, edges[:-1]) if g_lo <= lo < g_hi))
        seen = layout.label(f"seen in the gap: {pe['n_in_gap']}", font_size=20, color=P.GREEN)
        want = layout.label(f"smooth fit expects: {exp_gap:.1f}", font_size=20, color=P.TEAL)
        key = VGroup(seen, want).arrange(DOWN, buff=0.18, aligned_edge=LEFT)
        key.move_to([2.2, 2.0, 0], aligned_edge=LEFT)
        self.play(FadeOut(VGroup(pl, dots, band, band_l, low_l, high_l)),
                  FadeIn(pl2), FadeIn(band2), run_time=0.9)
        cap = layout.say(self, "Count the same orbits by closest approach.", cap, hold=False)
        self.play(FadeIn(bars, lag_ratio=0.15), FadeIn(seen), run_time=1.8)
        cap = layout.say(self, "Could one smooth population do that? Fit one to these "
                         "objects.", cap, hold=False)
        self.play(Create(smooth), run_time=2.2)
        self.play(FadeIn(want), run_time=0.5)
        self.wait(1.0)
        odds = odds_block(d["p_paper_epoch"]).move_to([2.2, 0.1, 0], aligned_edge=LEFT)
        cap = layout.say(self, "Chance alone rarely leaves the gap that empty.", cap,
                         hold=False)
        self.play(FadeIn(odds), Indicate(band2, color=P.RED, scale_factor=1.0), run_time=1.4)
        self.wait(1.6)

        # 3. a new object lands in the lane
        nb = new[0]
        k_new = int(np.searchsorted(edges, nb["q_au"], side="right") - 1)
        drop = Dot(pl2.p(nb["q_au"], top), radius=0.1, color=P.ORANGE).set_z_index(5)
        drop_l = layout.label(nb["name"], font_size=18, color=P.ORANGE, weight="BOLD")
        drop_l.next_to(pl2.p(nb["q_au"], top), UP, buff=0.18)
        cap = layout.say(self, f"Then {nb['name']} was found, inside the gap.", cap,
                         hold=False)
        self.play(FadeIn(drop), FadeIn(drop_l), run_time=0.6)
        self.play(drop.animate.move_to(pl2.p(nb["q_au"], counts_now[k_new] - 0.5)),
                  run_time=1.6)
        seen_now = layout.label(f"seen in the gap: {today['n_in_gap']}", font_size=20,
                                color=P.GREEN).move_to(seen, aligned_edge=LEFT)
        odds_now = odds_block(d["p_today"]).move_to(odds, aligned_edge=LEFT)
        self.play(FadeOut(bars), FadeIn(bars_of(pl2, edges, counts_now)), FadeOut(drop),
                  FadeOut(seen), FadeIn(seen_now), run_time=0.8)
        cap = layout.say(self, "The odds of chance rise. The lane is thin, not empty.", cap,
                         hold=False)
        self.play(FadeOut(odds), FadeIn(odds_now), run_time=0.8)
        self.play(Indicate(odds_now[0], color=P.RED, scale_factor=1.15), run_time=1.2)
        self.wait(0.8)
        cap = layout.say(self, "Paper: a distant planet would hurry orbits through "
                         "this lane.", cap, hold=False)
        self.play(Indicate(band2, color=P.RED, scale_factor=1.0), run_time=1.4)
        c_lo, c_hi = d["published_abundance_comparison_q_au"]
        share = VGroup(
            layout.label("paper: the gap should hold", font_size=18, color=P.SUBTLE),
            layout.label(f"{100 * d['published_gap_relative_abundance']:.0f}% as many "
                         "objects as", font_size=18, color=P.SUBTLE),
            layout.label(f"the {c_lo:.0f} to {c_hi:.0f} AU region", font_size=18,
                         color=P.SUBTLE),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        share.move_to([2.2, -1.5, 0], aligned_edge=LEFT)
        self.play(FadeIn(share), run_time=0.8)
        self.wait(1.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"The {g_lo:.0f} to {g_hi:.0f} AU lane is thin, as a distant planet "
                  "would keep it.", settle=1.0)
