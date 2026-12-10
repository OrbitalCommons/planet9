"""Lai (2016) -- the solar obliquity from Planet Nine as a closed form.

Bailey et al. and Gomes et al. integrate the secular equations numerically.
Lai solves them: the tilt of the Sun's equator is set by two frequencies, the
rate at which Planet Nine drives the tilt and the mismatch between the
precession of the Sun's spin and that of the planets' plane.

Everything drawn comes from anim.json -> papers -> p9-2016-obliquity-lai: the
two precession periods, the closed-form tilt history set against the numerical
integration of the Bailey et al. crate for the same planet, and the tilt
against effective semi-major axis; the paper's coefficients and range appear as
labelled comparisons.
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
    MathTex,
    Scene,
    SurroundingRectangle,
    Transform,
    ValueTracker,
    VGroup,
    Write,
    always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2016-obliquity-lai"


class ObliquityLai2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        cmp, pub, ref = d["compare"], d["published"], d["reference"]
        observed = d["observed_obliquity_deg"]
        age = d["age_gyr"]

        self.add(paper.scene_header(CRATE))

        # The plot fills the left of the stage and the formula stays pinned above
        # the notes on the right for the whole scene.
        geometry = dict(width=8.0, height=4.1, centre=(-1.7, 0.6))
        col_x = 3.0

        # 1. the closed form, read term by term while the plot it describes is drawn
        top = 8.0
        ax = Plot((0, age), (0, top), range(0, int(age) + 1), range(0, int(top) + 1, 2),
                  "time since the Solar System formed  (Gyr)", "tilt of the Sun's equator",
                  y_fmt="{:g}°", **geometry)
        goal = ax.hline(observed, P.GREEN, stroke_width=2.5)
        goal_lab = layout.label(f"observed today: {observed:.0f}°", font_size=16, color=P.GREEN)
        goal_lab.next_to(ax.p(0, observed), UP, buff=0.1, aligned_edge=LEFT).shift(RIGHT * 0.2)
        formula = ax.curve(cmp["t_gyr"], cmp["analytic_deg"], P.ORANGE, stroke_width=3.5)
        dots = VGroup(*[Dot(ax.p(t, y), radius=0.06, color=P.FG)
                        for t, y in zip(cmp["numerical_t_gyr"], cmp["numerical_deg"])])

        eq = MathTex(r"\theta", "=", r"\dfrac{2\,\Omega_y}{\Omega_z}",
                     r"\sin\!\left(\dfrac{\Omega_z\,t}{2}\right)").set_color(P.FG).scale(0.85)
        eq.move_to([col_x, 2.3, 0], aligned_edge=LEFT)

        def frame(part):
            return SurroundingRectangle(part, color=P.ORANGE, buff=0.07, corner_radius=0.05)

        planet = VGroup(
            layout.label(
                f"{cmp['mass_earth']:.0f} M⊕ at {cmp['a_au']:.0f} AU, e = {cmp['e']:.1f},\n"
                f"inclined {cmp['inclination_deg']:.0f}°",
                font_size=16, color=P.BLUE, weight="BOLD", line_spacing=0.9),
            layout.label(f"formula:  {cmp['analytic_final_deg']:.1f}°", font_size=18,
                         color=P.ORANGE, weight="BOLD"),
            layout.label(f"integration:  {cmp['numerical_final_deg']:.1f}°", font_size=18,
                         weight="BOLD"),
        ).arrange(DOWN, buff=0.16, aligned_edge=LEFT)
        planet.next_to(eq, DOWN, buff=0.4, aligned_edge=LEFT)
        periods = VGroup(
            layout.label(
                f"For {ref['mass_earth']:.0f} M⊕ at a√(1−e²) = {ref['a_tilde_au']:.0f} AU\n"
                f"and a {ref['spin_period_days']:.0f} day solar rotation:",
                font_size=16, line_spacing=0.9),
            layout.label(
                f"planets' plane turns in {ref['plane_precession_period_gyr']:.1f} Gyr\n"
                f"(paper: {pub['plane_precession_period_gyr']:.1f})",
                font_size=16, weight="BOLD", line_spacing=0.9),
            layout.label(
                f"Sun's spin axis turns in {ref['spin_precession_period_gyr']:.1f} Gyr\n"
                f"(paper: {pub['spin_precession_period_gyr']:.1f})",
                font_size=16, weight="BOLD", line_spacing=0.9),
        ).arrange(DOWN, buff=0.16, aligned_edge=LEFT)
        periods.next_to(planet, DOWN, buff=0.4, aligned_edge=LEFT)

        self.play(FadeIn(ax), Create(goal), FadeIn(goal_lab), Write(eq), run_time=1.2)
        cap = layout.say(self, "Lai writes the Sun's tilt as one formula.", hold=False)
        self.play(Create(formula), FadeIn(planet[:2]), rate_func=lambda s: s, run_time=2.5)
        box = frame(eq[2])
        self.play(Create(box), run_time=0.5)
        cap = layout.say(
            self, "Its size: Planet Nine's push over the mismatch of two precessions.", cap,
            settle=0.3)
        self.play(Transform(box, frame(eq[3])), run_time=0.5)
        cap = layout.say(self, "Its shape: that mismatch winding up over time.", cap, hold=False)
        clock = ValueTracker(0.0)
        tracer = always_redraw(lambda: Dot(
            ax.p(clock.get_value(),
                 float(np.interp(clock.get_value(), cmp["t_gyr"], cmp["analytic_deg"]))),
            radius=0.09, color=P.ORANGE).set_z_index(5))
        self.add(tracer)
        self.play(clock.animate.set_value(age), rate_func=lambda s: s, run_time=2.5)
        self.play(FadeOut(box), FadeOut(tracer), run_time=0.3)
        self.play(FadeIn(dots, lag_ratio=0.15), FadeIn(planet[2]), run_time=1.4)
        cap = layout.say(
            self, f"A full integration of the same planet ends at "
                  f"{cmp['numerical_final_deg']:.1f}°, not {cmp['analytic_final_deg']:.1f}°.",
            cap)
        self.play(FadeIn(periods, lag_ratio=0.4), run_time=1.5)
        cap = layout.say(self, "Both precession periods match the paper's.", cap)

        # 2. one formula maps every planet onto a tilt
        a_tilde = np.array(d["a_tilde_au"])
        top3 = 12.0
        ax3 = Plot((a_tilde[0], a_tilde[-1]), (0, top3), range(300, int(a_tilde[-1]) + 1, 100),
                   range(0, int(top3) + 1, 2), "effective semi-major axis  a√(1−e²)  (AU)",
                   f"tilt after {age:.1f} Gyr", y_fmt="{:g}°", **geometry)
        lo_a, hi_a = pub["a_tilde_range_au"]
        band = ax3.band(lo_a, hi_a, 0, top3, P.GREEN)
        band_lab = layout.label(f"paper: {lo_a:.0f} to {hi_a:.0f} AU", font_size=16,
                                color=P.GREEN)
        band_lab.next_to(ax3.p(0.5 * (lo_a + hi_a), top3), UP, buff=0.08)
        goal3 = ax3.hline(observed, P.GREEN, stroke_width=2.5)
        goal3_lab = layout.label(f"observed: {observed:.0f}°", font_size=16, color=P.GREEN)
        goal3_lab.next_to(ax3.p(a_tilde[-1], observed), UP, buff=0.1, aligned_edge=RIGHT)
        goal3_lab.shift(LEFT * 0.15)

        mass = ref["mass_earth"]
        family = [c for c in d["tilt_curves"] if c["mass_earth"] == mass]
        shades = (P.TEAL, P.ORANGE, P.RED)
        curves, marks = VGroup(), VGroup()
        legend = VGroup(layout.label(
            f"{mass:.0f} M⊕ planet, {family[0]['spin_period_days']:.0f} day solar rotation",
            font_size=16))
        for c, color in zip(family, shades):
            curves.add(ax3.curve(a_tilde, np.minimum(c["tilt_deg"], top3), color,
                                 stroke_width=3.2))
            need = c["a_tilde_for_observed_au"]
            text = f"inclined {c['inclination_deg']:.0f}°:  "
            if need is None:
                text += f"never reaches {observed:.0f}°"
            else:
                text += f"{observed:.0f}° at {need:.0f} AU"
                marks.add(Dot(ax3.p(need, observed), radius=0.09, color=color).set_z_index(4))
            legend.add(layout.label(text, font_size=16, color=color))
        legend.arrange(DOWN, buff=0.16, aligned_edge=LEFT)
        legend.next_to(eq, DOWN, buff=0.4, aligned_edge=LEFT)

        self.play(FadeOut(VGroup(ax, goal, goal_lab, formula, dots, planet, periods)),
                  FadeOut(cap), FadeIn(ax3), FadeIn(goal3), FadeIn(goal3_lab), FadeIn(legend[0]),
                  run_time=0.9)
        cap = layout.say(self, f"These curves use a {family[0]['spin_period_days']:.0f}-day solar rotation parameter.", hold=False)
        self.play(Create(curves, lag_ratio=0.3), FadeIn(legend[1:], lag_ratio=0.3), run_time=2.4)
        self.wait(1.0)

        # slide a planet outward along the 30° curve and read the tilt it leaves
        lead = family[1]
        lead_tilt = np.array(lead["tilt_deg"])
        slide = ValueTracker(a_tilde[0])

        def tilt_at():
            return float(np.interp(slide.get_value(), a_tilde, lead_tilt))

        bead = always_redraw(lambda: Dot(ax3.p(slide.get_value(), min(tilt_at(), top3)),
                                         radius=0.1, color=P.FG).set_z_index(6))

        def reading():
            g = VGroup(
                layout.label(f"a√(1−e²) = {slide.get_value():.0f} AU", font_size=18),
                layout.label(f"tilt {tilt_at():.1f}°", font_size=22, color=P.ORANGE,
                             weight="BOLD"),
            ).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
            return g.next_to(legend, DOWN, buff=0.5, aligned_edge=LEFT)

        live = always_redraw(reading)
        cap = layout.say(self, "Too close and the tilt swings back. Too far and the pull is weak.",
                         cap, hold=False)
        self.add(bead, live)
        self.play(slide.animate.set_value(a_tilde[-1]), rate_func=lambda s: s, run_time=4.0)
        self.play(FadeOut(bead), FadeOut(live), FadeIn(band), FadeIn(band_lab), FadeIn(marks),
                  run_time=0.8)
        self.wait(1.2)
        self.play(FadeOut(cap), run_time=0.3)

        reached = [c["a_tilde_for_observed_au"] for c in family
                   if c["a_tilde_for_observed_au"] is not None]
        layout.show_takeaway(
            self, f"For a {mass:.0f} M⊕ planet the formula puts {observed:.0f}° at "
                  f"{min(reached):.0f} to {max(reached):.0f} AU (paper: {lo_a:.0f} to "
                  f"{hi_a:.0f}).", settle=1.0)
