"""Clement & Kaib (2020) -- orbital precession in the distant solar system.

The giant planets make every distant orbit precess, each at its own pace, so a
cluster of apsides left to itself scrambles within a few hundred Myr; something
must keep re-aligning it. The paper's N-body runs find that Planet Nine does,
but also that 17 detections are too few: random orbits drawn 17 at a time still
look partly clustered. Reproduced in p9-2020-clement-precession; the precession
periods, the drift of the clustering and the random-sample distribution are the
crate's own (anim.json -> papers -> p9-2020-clement-precession). The share of
detectable survivors left anti-aligned is the paper's N-body result, which the
crate does not rerun; it is shown from the export's published_* keys and
labelled "paper:".
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    Arrow,
    Create,
    FadeIn,
    FadeOut,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
    linear,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, plot

CRATE = "p9-2020-clement-precession"
CENTRE = np.array([-4.0, -0.1, 0.0])
ARROW_LEN = 2.1  # scene units for R-bar = 1


def display_orbits(objs, reach=2.2):
    """(a_display, e) per object: a range-compressed so every orbit fits within
    ``reach`` of the Sun at aphelion, e exact."""
    amax = max(o["a_au"] for o in objs)
    raw = [(np.sqrt(o["a_au"] / amax), o["e"]) for o in objs]
    k = reach / max(a * (1 + e) for a, e in raw)
    return [(k * a, e) for a, e in raw]


def mean_arrow(varpis_deg, color=P.FG):
    v = np.deg2rad(np.asarray(varpis_deg))
    mx, my = np.mean(np.cos(v)), np.mean(np.sin(v))
    tip = CENTRE + ARROW_LEN * np.array([mx, my, 0.0])
    return Arrow(CENTRE, tip, buff=0, color=color, stroke_width=6,
                 max_tip_length_to_length_ratio=0.3).set_z_index(6)


def unit_arrows(varpis_deg, color, length=1.5, width=2.5):
    g = VGroup()
    for w in np.deg2rad(varpis_deg):
        tip = CENTRE + length * np.array([np.cos(w), np.sin(w), 0.0])
        g.add(Arrow(CENTRE, tip, buff=0, color=color, stroke_width=width,
                    max_tip_length_to_length_ratio=0.12).set_opacity(0.6))
    return g


def r_label(value):
    return layout.label(f"clustering R̄ = {value:.2f}", font_size=22, color=P.FG,
                        weight="BOLD").move_to([-6.6, 2.9, 0], aligned_edge=LEFT)


class ClementPrecession2020(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        objs = d["objects"]
        varpi0 = np.array([o["varpi_deg"] for o in objs])
        periods = np.array([o["giant_period_gyr"] for o in objs])
        shapes = display_orbits(objs)
        drift_t = np.array(d["drift"]["t_gyr"])
        drift_r = np.array(d["drift"]["r_bar"])
        t_max = float(drift_t[-1])

        self.add(paper.scene_header(CRATE))

        # 1. the Brown reference control, not Clement's observed 17 or clone eight
        sun = orbits.sun().move_to(CENTRE)
        t = ValueTracker(0.0)

        def varpis_now():
            return varpi0 + 360.0 * t.get_value() / periods

        def swarm():
            g = VGroup()
            for (a, e), w in zip(shapes, varpis_now()):
                g.add(orbits.ellipse_orbit(a, e, color=P.GREEN, varpi=np.deg2rad(w),
                                           stroke_width=1.8, opacity=0.8).shift(CENTRE))
            return g

        live = always_redraw(swarm)
        arrow = always_redraw(lambda: mean_arrow(varpis_now()))
        rlab = always_redraw(lambda: r_label(np.interp(t.get_value(), drift_t, drift_r)))
        rkey = layout.label("0 = random, 1 = all aligned", font_size=17, color=P.SUBTLE)
        rkey.move_to([-6.6, 2.5, 0], aligned_edge=LEFT)
        self.play(FadeIn(sun), Create(live), run_time=1.4)
        cap = layout.say(self, f"These {len(objs)} Brown reference orbits illustrate clustered long axes.",
                         hold=False)
        self.play(FadeIn(arrow), FadeIn(rlab), FadeIn(rkey), run_time=0.8)
        cap = layout.say(self, "The arrow averages their directions: longer means more "
                         "bunched.", cap, settle=0.4)

        # 2. the giant planets turn every orbit at its own pace
        pl = plot.Plot([0, t_max], [0, 1], np.arange(0, t_max + 0.5, 1.0),
                       [0, 0.25, 0.5, 0.75, 1.0], "time (billion years)", "clustering R̄",
                       width=5.6, height=3.6, centre=(3.3, 0.25))

        def upto():
            return drift_t <= max(t.get_value(), drift_t[1]) + 1e-9

        trace = always_redraw(lambda: pl.curve(drift_t[upto()], drift_r[upto()], P.ORANGE))
        self.play(FadeIn(pl), run_time=0.8)
        self.add(trace)
        cap = layout.say(self, "The giant planets turn each orbit at its own pace.", cap,
                         hold=False)
        self.play(t.animate.set_value(0.35 * t_max), run_time=6.0, rate_func=linear)

        n_obj = len(objs)
        null_mean = d["r_bar_null_mean_sample"]
        scrambled = drift_t[np.argmax(drift_r < null_mean)]
        level = pl.hline(null_mean, P.RED, stroke_width=2.5)
        level_lab = layout.label(f"dashed: {n_obj} random orbits", font_size=17, color=P.RED)
        level_lab.next_to(pl.p(t_max, 1.0), DOWN + LEFT, buff=0.1)
        self.play(Create(level), FadeIn(level_lab), run_time=0.8)
        cap = layout.say(
            self, f"Left alone, the bunching falls to the random level in about "
                  f"{1000 * scrambled:.0f} million years.", cap, hold=False)
        self.play(t.animate.set_value(0.75 * t_max), run_time=5.0, rate_func=linear)
        cap = layout.say(self, "In the paper's simulations, Planet9 keeps restoring it.",
                         cap, hold=False)
        share = d["published_detectable_antialigned_fraction_lower_bound"]
        epoch = d["published_survivor_epoch_gyr"]
        kept = VGroup(
            layout.label(f"paper: with Planet9, at least {share:.0%} of detectable",
                         font_size=18, color=P.SUBTLE),
            layout.label(f"survivors are anti-aligned with it after {epoch:.0f} billion years",
                         font_size=18, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.1).move_to([3.3, 2.75, 0])
        self.play(FadeIn(kept), run_time=0.6)
        self.play(t.animate.set_value(t_max), run_time=3.6, rate_func=linear)
        for m in (trace, live, arrow, rlab):
            m.clear_updaters()

        # 3. but seventeen orbits are a small sample
        ex = d["examples_17"]
        n17 = d["null"]["n_paper"]
        spokes = unit_arrows(ex[0]["varpi_deg"], P.FG)
        marrow = mean_arrow(ex[0]["varpi_deg"])
        exlab = r_label(ex[0]["r_bar"])
        self.play(FadeOut(VGroup(pl, trace, live, arrow, rlab, level, level_lab, kept)),
                  FadeIn(spokes), FadeIn(marrow), FadeIn(exlab), run_time=0.9)
        cap = layout.say(self, f"Now point {n17} orbits at random. Does the arrow vanish?",
                         cap, hold=False)

        def next_draw(draw, spokes, marrow, exlab):
            new = (unit_arrows(draw["varpi_deg"], P.FG), mean_arrow(draw["varpi_deg"]),
                   r_label(draw["r_bar"]))
            self.play(FadeOut(spokes), FadeOut(marrow), FadeOut(exlab),
                      *[FadeIn(m) for m in new], run_time=0.6)
            self.wait(0.5)
            return new

        for draw in ex[1:]:
            spokes, marrow, exlab = next_draw(draw, spokes, marrow, exlab)

        edges = np.array(d["null"]["edges"])
        frac = np.array(d["null"]["fraction_paper"])
        top = 0.16
        pl2 = plot.Plot([0, 0.8], [0, top], [0, 0.2, 0.4, 0.6, 0.8], [0, 0.04, 0.08, 0.12, 0.16],
                        f"clustering R̄ of {n17} random orbits", "share of draws",
                        width=5.6, height=3.4, centre=(3.3, 0.35))
        bars = VGroup(*[pl2.band(edges[k], edges[k + 1], 0, f, P.FG, opacity=0.45)
                        for k, f in enumerate(frac) if f > 0 and edges[k] < 0.8])
        mean = d["r_bar_null_mean_17"]
        p95 = d["r_bar_null_p95_17"]
        m1 = VGroup(pl2.vline(mean, P.RED, y_to=top * 0.97, stroke_width=2.5),
                    layout.label(f"average {mean:.2f}", font_size=17, color=P.RED)
                    .next_to(pl2.p(mean, top * 0.97), RIGHT, buff=0.12))
        m2 = VGroup(pl2.vline(p95, P.RED, y_to=top * 0.6, stroke_width=2.5),
                    layout.label(f"1 in 20 beats {p95:.2f}", font_size=17, color=P.RED)
                    .next_to(pl2.p(p95, top * 0.6), RIGHT, buff=0.12))
        self.play(FadeIn(pl2), run_time=0.7)
        cap = layout.say(self, f"Repeat {d['null']['n_draws']:,} times: the arrow is "
                         "never quite zero.", cap, hold=False)
        self.play(FadeIn(bars, lag_ratio=0.08), run_time=1.6)
        self.play(Create(m1), run_time=0.8)
        self.play(Create(m2), run_time=0.8)
        for draw in ex[:2]:
            spokes, marrow, exlab = next_draw(draw, spokes, marrow, exlab)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Even random sets of {n17} orbits look partly bunched: "
                  "more detections are needed.", settle=1.0)
