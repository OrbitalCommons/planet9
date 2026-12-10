"""Batygin & Brown (2021) -- injection of inner Oort cloud objects by Planet Nine.

Inner Oort cloud orbits have perihelia far beyond Neptune and would stay frozen
forever; Planet Nine's slow secular pull walks some perihelia down into the
distant Kuiper belt, so the observed sample is a mix of two populations. The
injected ones are herded into anti-alignment less strongly. Reproduced in
p9-2021-oort-cloud at reduced scale (mass-boosted secular Planet Nine, five
seeds); every particle track and every fraction shown is the crate's own
(anim.json -> papers -> p9-2021-oort-cloud).
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    AnnularSector,
    Arrow,
    Circle,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    GrowFromPoint,
    Indicate,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
    smooth,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, plot

CRATE = "p9-2021-oort-cloud"
ROSE_R = 1.6


def rose_frame(centre, radius):
    """Ring, shaded anti-aligned half and Planet Nine's direction (right, 0°)."""
    ring = Circle(radius=radius, color=P.MUTED, stroke_width=1.5).move_to(centre)
    half = AnnularSector(inner_radius=0, outer_radius=radius, start_angle=np.pi / 2,
                         angle=np.pi, color=P.SUBTLE, fill_opacity=0.12,
                         stroke_width=0).shift(centre)
    tip = centre + RIGHT * radius * 1.3
    p9 = Arrow(centre + RIGHT * radius, tip, buff=0, color=P.BLUE, stroke_width=4,
               max_tip_length_to_length_ratio=0.5)
    p9l = VGroup(
        layout.label("toward", font_size=17, color=P.BLUE),
        layout.label("Planet Nine", font_size=17, color=P.BLUE),
    ).arrange(DOWN, buff=0.08, aligned_edge=LEFT).next_to(tip, RIGHT, buff=0.12)
    away = layout.label("away", font_size=17, color=P.SUBTLE)
    away.next_to(centre + LEFT * radius, LEFT, buff=0.15)
    return VGroup(half, ring, p9, p9l, away)


def rose_bars(dvarpi_deg, centre, radius, color, n_bins=12):
    """Circular histogram of the angle between each orbit's long axis and
    Planet Nine's: wedge length is the share of the fullest bin."""
    v = np.asarray(dvarpi_deg) % 360.0
    counts, edges = np.histogram(v, bins=n_bins, range=(0, 360))
    frac = counts / max(counts.max(), 1)
    g = VGroup()
    for k, f in enumerate(frac):
        if f <= 0:
            continue
        g.add(AnnularSector(inner_radius=0, outer_radius=radius * f,
                            start_angle=np.deg2rad(edges[k]), angle=np.deg2rad(360 / n_bins),
                            color=color, fill_opacity=0.75, stroke_width=1,
                            stroke_color=P.BG).shift(centre))
    return g


class OortCloud2021(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        ps = [p for p in d["particles"] if p["injectable"]]
        q_cut = d["q_injection_au"]
        n_ok = d["n_injectable"]
        self.add(paper.scene_header(CRATE))

        # 1. perihelia walked down into the Kuiper belt
        a = np.array([p["a_au"] for p in ps])
        q0 = np.array([p["q0_au"] for p in ps])
        qm = np.array([p["q_min_au"] for p in ps])
        a_lo = 100.0 * np.floor(a.min() / 100.0)
        a_hi = 100.0 * np.ceil(a.max() / 100.0)
        q_top = 50.0 * np.ceil(q0.max() / 50.0)
        pl = plot.Plot([a_lo, a_hi], [0, q_top], np.arange(a_lo, a_hi + 1, 300),
                       np.arange(0, q_top + 1, 50), "orbit size a (AU)",
                       "closest approach to the Sun q (AU)", width=7.8, height=4.3,
                       centre=(-1.9, 0.6))
        belt = pl.band(a_lo, a_hi, 0, q_cut, P.GREEN, opacity=0.10)
        cut = pl.hline(q_cut, P.GREEN, stroke_width=2.5)
        belt_l = VGroup(
            layout.label("distant Kuiper belt:", font_size=18, color=P.GREEN),
            layout.label(f"q below {q_cut:.0f} AU", font_size=18, color=P.GREEN),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        belt_l.next_to(pl.p(a_hi, q_cut / 2), RIGHT, buff=0.25)
        cloud_l = VGroup(
            layout.label("inner Oort cloud:", font_size=18, color=P.FG),
            layout.label("far from the planets", font_size=18, color=P.FG),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        cloud_l.next_to(pl.p(a_hi, q_top), RIGHT, buff=0.25, aligned_edge=UP)

        s = ValueTracker(0.0)

        def q_now():
            return q0 + s.get_value() * (qm - q0)

        def cloud():
            return VGroup(*[
                Dot(pl.p(ak, qk), radius=0.05, color=P.TEAL if qk < q_cut else P.SUBTLE)
                for ak, qk in zip(a, q_now())])

        def tally():
            n_in = int(np.sum(q_now() < q_cut))
            return VGroup(
                layout.label(f"{n_in} of {n_ok}", font_size=30, color=P.TEAL, weight="BOLD"),
                layout.label("pulled into the belt", font_size=18, color=P.TEAL),
            ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to(
                cloud_l.get_corner(DOWN + LEFT) + DOWN * 0.7, aligned_edge=LEFT)

        dots = always_redraw(cloud)
        count = always_redraw(tally)
        self.play(FadeIn(pl), FadeIn(belt), Create(cut), FadeIn(belt_l), run_time=1.0)
        cap = layout.say(self, f"{n_ok} inner Oort cloud orbits. All stay far outside "
                         "the Kuiper belt.", hold=False)
        self.play(FadeIn(dots, lag_ratio=0.02), FadeIn(cloud_l), run_time=2.4)
        self.wait(1.4)
        self.add(count)
        cap = layout.say(self, f"Add Planet Nine for {d['equivalent_gyr']:.0f} billion years. "
                         "Its slow pull walks them inward.", cap, hold=False)
        self.play(s.animate.set_value(1.0), run_time=6.0, rate_func=smooth)
        for m in (dots, count):
            m.clear_updaters()
        ctrl = VGroup(
            layout.label(f"{d['n_control_crossed']} of {n_ok}", font_size=30, color=P.RED,
                         weight="BOLD"),
            layout.label("without Planet Nine", font_size=18, color=P.RED),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        ctrl.next_to(count, DOWN, buff=0.25, aligned_edge=LEFT)
        cap = layout.say(self, "Without Planet Nine, none of them move in.", cap, hold=False)
        self.play(FadeIn(ctrl), run_time=0.6)
        self.play(Indicate(ctrl, color=P.RED, scale_factor=1.08), run_time=1.2)
        self.wait(1.6)

        # 2. how well each population is herded
        left, right = np.array([-3.9, 0.2, 0]), np.array([2.3, 0.2, 0])
        pub = d["published"]

        def title(text, n, centre):
            return VGroup(
                layout.label(text, font_size=20, weight="BOLD"),
                layout.label(f"{n} simulated orbits", font_size=17, color=P.SUBTLE),
            ).arrange(DOWN, buff=0.1).next_to(centre + UP * ROSE_R, UP, buff=0.3)

        def value(f, color, centre):
            return layout.label(f"{100 * f:.0f}% point away", font_size=22, color=color,
                                weight="BOLD").next_to(centre + DOWN * ROSE_R, DOWN, buff=0.25)

        def published(f, above):
            return layout.label(f"paper: {100 * f:.0f}%", font_size=18,
                                color=P.FG).next_to(above, DOWN, buff=0.12)

        fr_kb, fr_ioc = rose_frame(left, ROSE_R), rose_frame(right, ROSE_R)
        bars_kb = rose_bars(d["dvarpi_scattered_deg"], left, ROSE_R, P.FG)
        bars_ioc = rose_bars(d["dvarpi_ioc_deg"], right, ROSE_R, P.TEAL)
        t_kb = title("Kuiper belt natives", len(d["dvarpi_scattered_deg"]), left)
        t_ioc = title("Oort cloud recruits", len(d["dvarpi_ioc_deg"]), right)
        v_kb = value(d["f_varpi_scattered"], P.FG, left)
        v_ioc = value(d["f_varpi_ioc"], P.TEAL, right)
        p_kb = published(pub["f_varpi_scattered"], v_kb)
        p_ioc = published(pub["f_varpi_ioc"], v_ioc)

        self.play(FadeOut(VGroup(pl, belt, cut, belt_l, cloud_l, dots, count, ctrl)),
                  FadeIn(fr_kb), FadeIn(t_kb), run_time=0.9)
        cap = layout.say(self, "Which way do the long axes point? Natives mostly point "
                         "away.", cap, hold=False)
        self.play(GrowFromPoint(bars_kb, left), run_time=1.8)
        self.play(FadeIn(v_kb), run_time=0.6)
        self.wait(1.0)
        self.play(FadeIn(fr_ioc), FadeIn(t_ioc), run_time=0.6)
        cap = layout.say(self, "The recruits from the Oort cloud are herded less tightly.",
                         cap, hold=False)
        self.play(GrowFromPoint(bars_ioc, right), run_time=1.8)
        self.play(FadeIn(v_ioc), run_time=0.6)
        self.wait(0.8)
        cap = layout.say(self, "This simplified model lands below the paper but keeps "
                         "the order.", cap, hold=False)
        self.play(FadeIn(p_kb), FadeIn(p_ioc), run_time=0.8)
        self.play(Indicate(VGroup(v_kb, p_kb), color=P.FG, scale_factor=1.06),
                  Indicate(VGroup(v_ioc, p_ioc), color=P.TEAL, scale_factor=1.06),
                  run_time=1.6)
        self.wait(1.0)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Planet Nine pulls Oort cloud orbits in, and herds them less tightly.",
            settle=1.0)
