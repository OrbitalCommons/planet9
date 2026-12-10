"""Lu & Laughlin (2022) -- tilting Uranus with a migrating Planet Nine.

As Planet Nine migrates outward, the precession of Uranus' orbit slows until it
matches the precession of Uranus' spin axis. Caught in that secular spin-orbit
resonance, the spin axis is dragged over. The paper tests this in N-body runs
and finds it works only if Uranus once precessed about a hundred times faster
than it does today.

Everything drawn comes from anim.json -> papers -> p9-2022-uranus-tilt: the
resonant equilibrium, the integrated sweep through resonance, the peak tilt
against precession rate, and Uranus' present precession constant, all from the
reproduction crate's single-resonance spin model; the paper's N-body numbers
appear as labelled comparisons.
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
    Line,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2022-uranus-tilt"


TILT_RANGE = (0, 120)
TILT_TICKS = range(0, 121, 30)


def today_line(ax, uranus):
    """Uranus' present tilt as a dashed line across ``ax`` with its label."""
    line = ax.hline(uranus, P.GREEN, stroke_width=2.5)
    lab = layout.label(f"Uranus today: {uranus:.0f}°", font_size=16, color=P.GREEN)
    lab.next_to(line.get_start(), UP, buff=0.1, aligned_edge=LEFT).shift(RIGHT * 0.2)
    return VGroup(line, lab)


class UranusTilt2022(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pub, show, band = d["published"], d["showcase"], d["band"]
        uranus = d["uranus_obliquity_deg"]
        alpha_show = d["showcase_alpha_arcsec_yr"]

        self.add(paper.scene_header(CRATE))

        # 1. the resonant equilibrium the spin axis follows
        state = d["cassini_state_2"]
        ratio, held = np.array(state["ratio"]), np.array(state["obliquity_deg"])
        r_lo, r_hi = ratio[0], 25
        ax = Plot((r_lo, r_hi), TILT_RANGE, [0.1, 0.3, 1, 3, 10], TILT_TICKS,
                  "spin precession rate ÷ orbit precession rate", "tilt of the spin axis",
                  width=9.6, height=4.1, centre=(0.2, 0.6), x_log=True, y_fmt="{:g}°")
        branch = ax.curve(ratio, held, P.TEAL, stroke_width=3.5)
        today = today_line(ax, uranus)
        match = ax.vline(1, P.SUBTLE, y_to=d["cassini_asymptote_deg"], stroke_width=2)
        match_lab = layout.label("rates match", font_size=16, color=P.SUBTLE)
        match_lab.next_to(ax.p(1, 8), RIGHT, buff=0.15)

        # a spin axis caught in the resonance rides the curve as the ratio climbs
        climb = ValueTracker(np.log10(r_lo))

        def held_now():
            return float(np.interp(10 ** climb.get_value(), ratio, held))

        rider = always_redraw(lambda: Dot(ax.p(10 ** climb.get_value(), held_now()), radius=0.1,
                                          color=P.FG).set_z_index(5))
        rider_lab = always_redraw(lambda: layout.label(
            f"tilt {held_now():.0f}°", font_size=18, color=P.TEAL, weight="BOLD")
            .next_to(rider, DOWN, buff=0.2).shift(RIGHT * 0.5))

        self.play(FadeIn(ax), FadeIn(today), Create(match), FadeIn(match_lab), run_time=1.0)
        cap = layout.say(self, "As Planet Nine moves out, Uranus' orbit precesses more slowly.",
                         hold=False)
        self.play(Create(branch), run_time=2.2)
        self.play(FadeIn(rider, scale=2.0), FadeIn(rider_lab), run_time=0.5)
        self.wait(0.6)
        cap = layout.say(self, "A spin axis caught in the resonance tips over as the ratio climbs.",
                         cap, hold=False)
        self.play(climb.animate.set_value(np.log10(r_hi)), run_time=3.5)
        self.wait(0.8)

        # 2. the integrated sweep
        t_end = show["t_myr"][-1]
        ax2 = Plot((0, t_end), TILT_RANGE, range(0, int(t_end) + 1, 50), TILT_TICKS,
                   "time  (million years)", "tilt of Uranus' spin axis",
                   width=8.0, height=4.1, centre=(-1.7, 0.6), y_fmt="{:g}°")
        sweep = ax2.curve(show["t_myr"], show["obliquity_deg"], P.ORANGE, stroke_width=3.5)
        today2 = today_line(ax2, uranus)
        notes = VGroup(
            layout.label(f"spin precession rate\n{alpha_show:.1f}″ per year",
                         font_size=16, color=P.ORANGE, weight="BOLD", line_spacing=0.9),
            layout.label(f"reproduced peak:  {show['peak_deg']:.0f}°", font_size=18,
                         color=P.ORANGE, weight="BOLD"),
            layout.label(f"paper: N-body {pub['showcase_peak_deg']:.0f}°", font_size=18,
                         weight="BOLD"),
            layout.label(
                f"paper: all stable runs\n{pub['peak_range_deg'][0]:.0f}° to "
                f"{pub['peak_range_deg'][1]:.0f}°", font_size=16, line_spacing=0.9),
        ).arrange(DOWN, buff=0.2, aligned_edge=LEFT)
        notes.move_to([3.2, 1.55, 0], aligned_edge=LEFT)

        # Uranus itself, its spin axis tipping as the sweep is integrated
        clock = ValueTracker(0.0)

        def tilt_now():
            return float(np.interp(clock.get_value(), show["t_myr"], show["obliquity_deg"]))

        hub = np.array([4.7, -1.2, 0.0])
        globe = Circle(radius=0.5, color=P.GREEN, stroke_width=2).set_fill(P.GREEN, opacity=0.25)
        globe.move_to(hub)
        orbit_plane = Line(hub + LEFT * 1.4, hub + RIGHT * 1.4, color=P.SUBTLE, stroke_width=1.6)
        axis = always_redraw(lambda: Line(hub + DOWN * 0.9, hub + UP * 0.9, color=P.ORANGE,
                                          stroke_width=4)
                             .rotate(-np.radians(tilt_now()), about_point=hub))
        tilt_lab = always_redraw(lambda: layout.label(
            f"spin axis tilted {tilt_now():.0f}°", font_size=18, color=P.ORANGE, weight="BOLD")
            .move_to(hub + DOWN * 1.2))
        tracer = always_redraw(lambda: Dot(ax2.p(clock.get_value(), tilt_now()), radius=0.07,
                                           color=P.FG).set_z_index(5))
        self.play(FadeOut(VGroup(ax, branch, today, match, match_lab, rider, rider_lab)),
                  FadeOut(cap), FadeIn(ax2), FadeIn(today2), FadeIn(globe), FadeIn(orbit_plane),
                  FadeIn(axis), FadeIn(tilt_lab), FadeIn(notes[0]), run_time=0.9)
        cap = layout.say(self, f"Orbit precession slows from {show['g_initial_arcsec_yr']:.2f} to "
                         f"{show['g_final_arcsec_yr']:.2f} arcseconds yearly.", hold=False)
        self.add(tracer)
        self.play(Create(sweep), clock.animate.set_value(t_end), rate_func=lambda s: s,
                  run_time=4.5)
        self.play(FadeIn(notes[1:], lag_ratio=0.3), run_time=1.0)
        cap = layout.say(
            self, f"Our one-resonance model stops at {show['peak_deg']:.0f}°. The paper's "
                  f"N-body run reaches {pub['showcase_peak_deg']:.0f}°.", cap)

        # 3. the catch: how fast Uranus must precess
        alpha = np.array(band["alpha_arcsec_yr"])
        peak = np.array(band["peak_deg"])
        a_now = d["alpha_today_arcsec_yr"]
        ax3 = Plot((alpha[0], 7), TILT_RANGE, [0.01, 0.1, 1, 5], TILT_TICKS,
                   "Uranus' spin precession rate  (arcseconds per year)", "peak tilt reached",
                   width=9.6, height=3.9, centre=(0.2, 0.85), x_log=True, y_fmt="{:g}°")
        reach = ax3.curve(alpha, peak, P.ORANGE, stroke_width=3.5)
        today3 = today_line(ax3, uranus)
        now_dot = Dot(ax3.p(a_now, band["peak_today_deg"]), radius=0.1,
                      color=P.GREEN).set_z_index(4)
        now_lab = layout.label(
            f"today: {a_now:.3f}″ per year\n(paper: {pub['alpha_today_arcsec_yr']:.3f}″)\n"
            f"reaches {band['peak_today_deg']:.0f}°",
            font_size=16, color=P.GREEN, line_spacing=0.9)
        now_lab.next_to(now_dot, DOWN, buff=0.3, aligned_edge=LEFT).shift(RIGHT * 0.35)
        need_dot = Dot(ax3.p(alpha_show, band["peak_at_showcase_alpha_deg"]), radius=0.1,
                       color=P.ORANGE).set_z_index(4)
        need_lab = layout.label(
            f"same spin rate: {alpha_show:.1f}″ per year\n"
            f"new sweep reaches {band['peak_at_showcase_alpha_deg']:.1f}°",
            font_size=16, color=P.ORANGE, line_spacing=0.9)
        need_lab.next_to(need_dot, DOWN, buff=0.2, aligned_edge=RIGHT)
        self.play(FadeOut(VGroup(ax2, sweep, today2, notes, globe, orbit_plane, axis, tilt_lab,
                                 tracer)),
                  FadeOut(cap), FadeIn(ax3), FadeIn(today3), run_time=0.9)
        cap = layout.say(self, f"A different sweep: orbit precession from {band['g_initial_arcsec_yr']:g} "
                         f"to {band['g_final_arcsec_yr']:g} arcseconds yearly.",
                         hold=False)
        self.play(Create(reach), run_time=2.0)
        self.wait(0.8)
        self.play(FadeIn(now_dot, scale=2.0), FadeIn(now_lab), run_time=0.6)
        cap = layout.say(
            self, f"At today's rate the tilt stalls at {band['peak_today_deg']:.0f}°.", cap)
        self.play(FadeIn(need_dot, scale=2.0), FadeIn(need_lab), run_time=0.6)
        cap = layout.say(
            self, f"The paper's run needs a rate {d['alpha_enhancement']:.0f} times today's.",
            cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"The equilibrium approaches {d['cassini_asymptote_deg']:.0f}°. "
                  f"Our first sweep: {show['peak_deg']:.0f}°; paper: {pub['showcase_peak_deg']:.0f}°.", settle=1.0)
