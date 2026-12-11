"""Batygin & Nesvorný (2024) -- self-gravity of the inner Oort cloud.

If the inner Oort cloud holds a few Earth masses, its own smooth gravity
(a flattened Miyamoto-Nagai halo) drives slow von Zeipel-Lidov-Kozai-like
cycles in which a distant orbit trades perihelion for inclination. The cycles
reach observationally interesting perihelia, but the orbit turns too slowly for
them to matter within the age of the Sun. Reproduced in p9-2024-oort-selfgrav:
the secular trajectories and the timescales are the crate's own (anim.json ->
papers -> p9-2024-oort-selfgrav). Every timescale shown is the export's local
precession timescale 2π/|ω̇| at a stated ω, not an integrated cycle period; the
curves include the giant planets, and the cloud-only and giant-planets-only
curves are drawn beside them.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Circle,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    Indicate,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
    linear,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, plot

CRATE = "p9-2024-oort-selfgrav"
HALO_STEPS = (1.0, 0.75, 0.5, 0.3)  # shading rings, as fractions of the cloud's scale


class OortSelfgrav2024(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        age = d["age_gyr"]
        cloud = d["cloud"]
        tr = d["headline_track"]
        a_orb = d["a_au"]
        # The labels below call the timescale local; fail if the export stops meaning that.
        if not d["timescale_definition"].startswith("local"):
            raise ValueError(f"unexpected timescale: {d['timescale_definition']!r}")
        self.add(paper.scene_header(CRATE))

        # 1. the cloud to scale
        k = 2.6 / cloud["b_tilde_au"]
        c = np.array([-3.4, 0.2, 0])
        halo = VGroup(*[Circle(radius=k * f * cloud["b_tilde_au"], stroke_width=0)
                        .set_fill(P.PURPLE, opacity=0.08).move_to(c) for f in HALO_STEPS])
        sun = orbits.sun(radius=0.03).move_to(c)
        nep = Circle(radius=k * dataio.body("Neptune")["a_au"], color=P.ORANGE,
                     stroke_width=3).move_to(c)
        orbit = orbits.ellipse_orbit(k * a_orb, 1 - tr["q0_au"] / a_orb, color=P.GREEN,
                                     stroke_width=3, varpi=np.deg2rad(200)).shift(c)
        cloud_l = VGroup(
            layout.label("inner Oort cloud", font_size=21, color=P.PURPLE, weight="BOLD"),
            layout.label(f"about {cloud['m_ioc_earth']:.0f} Earth masses of icy bodies",
                         font_size=19, color=P.PURPLE),
            layout.label(f"spread over about {cloud['b_tilde_au']:.0f} AU", font_size=19,
                         color=P.PURPLE),
        ).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
        nep_l = layout.label("orange speck: Neptune's orbit", font_size=19, color=P.ORANGE)
        orb_l = layout.label(f"green: one orbit of size {a_orb:.0f} AU", font_size=19,
                             color=P.GREEN)
        lab = VGroup(cloud_l, nep_l, orb_l).arrange(DOWN, buff=0.32, aligned_edge=LEFT)
        lab.move_to([1.9, 0.4, 0], aligned_edge=LEFT)
        self.play(FadeIn(sun), Create(nep), FadeIn(nep_l), run_time=0.8)
        cap = layout.say(self, "Far beyond Neptune, a thin cloud of icy bodies may "
                         "surround the Sun.", hold=False)
        self.play(FadeIn(halo, lag_ratio=0.4), FadeIn(cloud_l), run_time=2.4)
        self.wait(0.8)
        cap = layout.say(self, "Could the cloud's own gravity reshape an orbit inside it?",
                         cap, hold=False)
        self.play(Create(orbit), FadeIn(orb_l), run_time=2.2)
        self.play(Indicate(halo, color=P.PURPLE, scale_factor=1.04), run_time=1.4)
        self.wait(0.4)

        # 2. one orbit, followed: closest approach traded for tilt
        t = np.array(tr["t_gyr"])
        q = np.array(tr["q_au"])
        inc = np.array(tr["i_deg"])
        t_end = float(t[-1])
        q_lo = 20.0 * np.floor(q.min() / 20.0)
        q_hi = 20.0 * np.ceil(np.round(q.max(), 6) / 20.0)
        i_lo, i_hi = 2.0 * np.floor(inc.min() / 2.0), 2.0 * np.ceil(inc.max() / 2.0)
        t_ticks = np.arange(0, t_end, 10)
        plq = plot.Plot([0, t_end], [q_lo, q_hi], t_ticks, np.arange(q_lo, q_hi + 1, 20),
                        "time (billion years)", "closest approach (AU)", width=9.0, height=1.9,
                        centre=(-1.0, 1.9))
        pli = plot.Plot([0, t_end], [i_lo, i_hi], t_ticks, np.arange(i_lo, i_hi + 0.1, 2),
                        "time (billion years)", "tilt (degrees)", width=9.0, height=1.9,
                        centre=(-1.0, -0.85))
        prog = ValueTracker(0.0)

        def upto():
            return max(2, int(prog.get_value() * (len(t) - 1)) + 1)

        cq = always_redraw(lambda: plq.curve(t[:upto()], q[:upto()], P.GREEN, stroke_width=3.5))
        ci = always_redraw(lambda: pli.curve(t[:upto()], inc[:upto()], P.ORANGE,
                                             stroke_width=3.5))
        now_q = always_redraw(lambda: Dot(plq.p(t[upto() - 1], q[upto() - 1]), radius=0.08,
                                          color=P.GREEN).set_z_index(5))
        now_i = always_redraw(lambda: Dot(pli.p(t[upto() - 1], inc[upto() - 1]), radius=0.08,
                                          color=P.ORANGE).set_z_index(5))
        sun_q = plq.band(0, age, q_lo, q_hi, P.TEAL, opacity=0.2)
        sun_i = pli.band(0, age, i_lo, i_hi, P.TEAL, opacity=0.2)
        side = VGroup(
            layout.label("shaded: the Sun's", font_size=18, color=P.TEAL),
            layout.label(f"age, {age:.1f} billion", font_size=18, color=P.TEAL),
            layout.label("years", font_size=18, color=P.TEAL),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to([4.0, 2.0, 0], aligned_edge=LEFT)
        drift = VGroup(
            layout.label("in that time:", font_size=18, color=P.GREEN),
            layout.label(f"{tr['q0_au']:.0f} to {tr['q_at_age_au']:.0f} AU", font_size=22,
                         color=P.GREEN, weight="BOLD"),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to([4.0, 0.75, 0], aligned_edge=LEFT)
        cycle = VGroup(
            layout.label("turning time at the", font_size=18, color=P.FG),
            layout.label(f"starting rate (ω = {tr['omega0_deg']:.0f}°):", font_size=18,
                         color=P.FG),
            layout.label(f"{tr['timescale_gyr']:.0f} billion years", font_size=22, color=P.FG,
                         weight="BOLD"),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to([4.0, -0.75, 0], aligned_edge=LEFT)
        self.play(FadeOut(VGroup(halo, sun, nep, orbit, lab)), FadeIn(plq), FadeIn(pli),
                  run_time=0.9)
        self.add(cq, ci, now_q, now_i)
        cap = layout.say(self, "Follow that orbit. The cloud pulls it closer in and "
                         "flattens its tilt.", cap, hold=False)
        f_age = age / t_end
        self.play(prog.animate.set_value(f_age), run_time=3.6, rate_func=linear)
        cap = layout.say(self, "But that small drift took the Sun's whole lifetime.", cap,
                         hold=False)
        self.play(FadeIn(sun_q), FadeIn(sun_i), FadeIn(side), run_time=0.8)
        self.play(FadeIn(drift), run_time=0.6)
        self.wait(1.2)
        cap = layout.say(self, "Run the clock far past today and the orbit swings out and back.", cap,
                         hold=False)
        self.play(prog.animate.set_value(1.0), FadeIn(cycle), run_time=5.0, rate_func=linear)
        for m in (cq, ci, now_q, now_i):
            m.clear_updaters()
        self.wait(0.6)

        # 3. the local turning time across the cloud: both pulls, and each alone
        tc = d["timescale_curves"]
        a = np.array(tc["a_au"])
        cv = next(v for v in tc["curves"] if v["m_ioc_earth"] == cloud["m_ioc_earth"])
        ys = np.array(cv["timescale_gyr"])
        ys_cloud = np.array(cv["cloud_only_timescale_gyr"])
        ys_giant = np.array(tc["giant_only_timescale_gyr"])
        a0, a1 = float(a[0]), float(a[-1])
        decades = np.log10(np.concatenate([ys, ys_cloud, ys_giant, [age]]))
        y_lo, y_hi = 10.0 ** np.floor(decades.min()), 10.0 ** np.ceil(decades.max())
        y_ticks = 10.0 ** np.arange(np.log10(y_lo), np.log10(y_hi) + 0.5)
        pl = plot.Plot([a0, a1], [y_lo, y_hi], np.arange(a0, a1 + 1, 500), y_ticks,
                       "orbit size a (AU)", "local turning time (billion years)", width=8.2,
                       height=4.1, centre=(-1.6, 0.55), y_log=True)
        done = pl.band(a0, a1, y_lo, age, P.TEAL, opacity=0.2)
        age_line = pl.hline(age, P.TEAL, stroke_width=2.5)
        age_l = VGroup(
            layout.label("below the line: shorter", font_size=18, color=P.TEAL),
            layout.label("than the Sun's age", font_size=18, color=P.TEAL),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        age_l.next_to(pl.p(a1, age), RIGHT, buff=0.25)
        curve = pl.curve(a, ys, P.FG, stroke_width=4)
        curve_cloud = pl.curve(a, ys_cloud, P.PURPLE)
        curve_giant = pl.curve(a, ys_giant, P.ORANGE)
        both = "cloud and giant planets" if tc["includes_giant_planets"] else "cloud alone"
        key = VGroup(
            layout.label(f"white: {both}", font_size=18, color=P.FG),
            layout.label("purple: cloud alone", font_size=18, color=P.PURPLE),
            layout.label("orange: giant planets alone", font_size=18, color=P.ORANGE),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        key.move_to(pl.p(a0, y_hi) + RIGHT * 0.3 + DOWN * 0.1, aligned_edge=UP + LEFT)
        who = layout.label(f"orbits with closest approach {tc['q_au']:.0f} AU, tilted "
                           f"{tc['i_deg']:.0f}°, at orientation ω = {tc['omega_deg']:.0f}°",
                           font_size=18, color=P.SUBTLE)
        who.move_to([-1.6, 2.95, 0])
        at = ValueTracker(a0)
        rider = always_redraw(lambda: Dot(
            pl.p(at.get_value(), np.interp(at.get_value(), a, ys)), radius=0.09,
            color=P.FG).set_z_index(5))
        readout = always_redraw(lambda: VGroup(
            layout.label(f"at {at.get_value():.0f} AU", font_size=19, color=P.FG),
            layout.label(f"{np.interp(at.get_value(), a, ys):.0f} billion years", font_size=24,
                         color=P.FG, weight="BOLD"),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to([2.9, 1.9, 0], aligned_edge=LEFT))
        self.play(FadeOut(VGroup(plq, pli, cq, ci, now_q, now_i, sun_q, sun_i, side, drift,
                                 cycle)), FadeIn(pl), FadeIn(who), run_time=0.9)
        cap = layout.say(self, "How slowly do orbits turn elsewhere in the cloud?", cap,
                         hold=False)
        self.play(Create(curve), FadeIn(key[0]), run_time=2.0)
        cap = layout.say(self, "The cloud alone would turn them far more slowly than the "
                         "giant planets do.", cap, hold=False)
        self.play(Create(curve_cloud), Create(curve_giant), FadeIn(key[1:]), run_time=2.0)
        self.play(FadeIn(done), Create(age_line), FadeIn(age_l), run_time=0.9)
        self.add(rider, readout)
        cap = layout.say(self, "At these rates only the innermost orbits turn once within "
                         "the Sun's age.", cap, hold=False)
        self.play(at.animate.set_value(a1), run_time=3.2)
        self.play(at.animate.set_value(a_orb), run_time=2.0)
        for m in (rider, readout):
            m.clear_updaters()
        ratio = layout.label(f"{d['timescale_over_age']:.1f}× the Sun's age", font_size=19,
                             color=P.RED, weight="BOLD")
        ratio.next_to(readout, DOWN, buff=0.14, aligned_edge=LEFT)
        alone = VGroup(
            layout.label("cloud alone:", font_size=19, color=P.PURPLE),
            layout.label(f"{np.interp(a_orb, a, ys_cloud):.0f} billion years", font_size=19,
                         color=P.PURPLE, weight="BOLD"),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        alone.next_to(ratio, DOWN, buff=0.3, aligned_edge=LEFT)
        self.play(FadeIn(ratio), run_time=0.6)
        self.play(FadeIn(alone), run_time=0.6)
        self.wait(1.4)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "The cloud's own gravity is real but too slow to shape the distant orbits.",
            settle=1.0)
