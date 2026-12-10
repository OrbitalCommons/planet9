"""Bailey, Batygin & Brown (2016) -- solar obliquity induced by Planet Nine.

The Sun's equator is tilted six degrees to the planets' plane. The paper
integrates the secular spin-orbit equations for 4.5 Gyr and asks, over a grid
of Planet Nine mass, semi-major axis and eccentricity, what inclination the
planet needs to produce that tilt from an aligned start.

Everything drawn comes from anim.json -> papers -> p9-2016-obliquity: the
integrated tilt histories and the solved inclination in every grid cell, both
from the reproduction crate's integrator.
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
    Line,
    ManimColor,
    Rectangle,
    Scene,
    SurroundingRectangle,
    ValueTracker,
    VGroup,
    always_redraw,
    interpolate_color,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, timing
from p9_manim.plot import Plot

CRATE = "p9-2016-obliquity"

CELL_W, CELL_H = 0.64, 0.6


def survey_panel(survey, a_grid, e_grid, lo, hi, show_e):
    """One mass of the survey: a (across) by e (up), each cell carrying the
    inclination that yields the observed tilt."""
    g = VGroup()
    g.boxes = {}
    cells = {(c["a_au"], round(c["e"], 2)): c for c in survey["cells"]}
    for ix, a in enumerate(a_grid):
        for iy, e in enumerate(e_grid):
            c = cells.get((a, round(e, 2)))
            if c is None:
                continue
            box = Rectangle(width=CELL_W * 0.94, height=CELL_H * 0.92, stroke_width=0)
            box.move_to([ix * CELL_W, iy * CELL_H, 0])
            g.boxes[(a, round(e, 2))] = box
            need = c["required_i_deg"]
            if need is None:
                box.set_fill(P.RED, opacity=0.3)
                g.add(box)
                continue
            shade = interpolate_color(ManimColor(P.TEAL), ManimColor(P.ORANGE),
                                      (need - lo) / (hi - lo))
            box.set_fill(shade, opacity=0.85)
            num = layout.label(f"{need:.0f}", font_size=16, color=P.BG, weight="BOLD")
            num.move_to(box)
            g.add(box, num)
    for ix, a in enumerate(a_grid):
        g.add(layout.label(f"{a:.0f}", font_size=16, color=P.SUBTLE)
              .move_to([ix * CELL_W, -0.62 * CELL_H - 0.12, 0]))
    if show_e:
        for iy, e in enumerate(e_grid):
            g.add(layout.label(f"{e:.1f}", font_size=16, color=P.SUBTLE)
                  .move_to([-0.62 * CELL_W - 0.18, iy * CELL_H, 0]))
    title = layout.label(f"{survey['mass_earth']:.0f} M⊕", font_size=18, color=P.BLUE,
                         weight="BOLD")
    title.move_to([0.5 * (len(a_grid) - 1) * CELL_W, (len(e_grid) - 0.5) * CELL_H + 0.2, 0])
    g.add(title)
    return g


class Obliquity2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        show, nominal, pub = d["showcase"], d["nominal"], d["published"]
        observed = d["observed_obliquity_deg"]
        age = d["age_gyr"]

        self.add(paper.scene_header(CRATE))

        # 1. the tilt grows over the age of the Solar System
        top = 10.0
        ax = Plot((0, age), (0, top), range(0, int(age) + 1), range(0, int(top) + 1, 2),
                  "time since the Solar System formed  (Gyr)", "tilt of the Sun's equator",
                  width=8.0, height=4.1, centre=(-1.7, 0.6), y_fmt="{:g}°")
        target = ax.hline(observed, P.GREEN, stroke_width=2.5)
        target_lab = layout.label(f"observed today: {observed:.0f}°", font_size=16,
                                  color=P.GREEN)
        target_lab.next_to(ax.p(0, observed), UP, buff=0.1, aligned_edge=LEFT).shift(RIGHT * 0.2)
        head = layout.label(
            f"{show['mass_earth']:.0f} M⊕ planet at {show['a_au']:.0f} AU, e = {show['e']:.1f}",
            font_size=16, color=P.ORANGE, weight="BOLD")
        head.move_to(ax.p(0, top), aligned_edge=LEFT).shift(RIGHT * 0.2 + DOWN * 0.25)

        curves, tags = VGroup(), VGroup()
        for h in show["histories"]:
            curves.add(ax.curve(h["t_gyr"], h["obliquity_deg"], P.ORANGE, stroke_width=3.2))
            tags.add(layout.label(
                f"inclined {h['i9_deg']:.0f}°:  {h['final_obliquity_deg']:.1f}°",
                font_size=16, color=P.ORANGE)
                .next_to(ax.p(age, h["final_obliquity_deg"]), RIGHT, buff=0.2))

        # the tilt itself, drawn to scale: Sun's equator against the planets' plane,
        # driven by the 20° history as it is integrated
        lead = show["histories"][1]
        t_now = ValueTracker(0.0)

        def tilt_now():
            return float(np.interp(t_now.get_value(), lead["t_gyr"], lead["obliquity_deg"]))

        hub = np.array([4.7, -1.85, 0.0])
        arm = 1.7
        sun = Dot(hub, radius=0.16, color=P.SUN).set_z_index(3)
        equator = Line(hub + LEFT * arm, hub + RIGHT * arm, color=P.SUN, stroke_width=3)
        eq_lab = layout.label("Sun's equator", font_size=16, color=P.SUN)
        eq_lab.next_to(hub + RIGHT * arm, DOWN, buff=0.12).align_to(hub + RIGHT * arm, RIGHT)
        plane = always_redraw(lambda: Line(hub + LEFT * arm, hub + RIGHT * arm, color=P.FG,
                                           stroke_width=3).rotate(np.radians(tilt_now()),
                                                                  about_point=hub))
        plane_lab = always_redraw(lambda: layout.label(
            f"planets' plane  {tilt_now():.1f}°", font_size=17, color=P.FG, weight="BOLD")
            .next_to(hub + RIGHT * arm, UP, buff=0.14 + arm * np.tan(np.radians(tilt_now())))
            .align_to(hub + RIGHT * arm, RIGHT))
        tracer = always_redraw(lambda: Dot(ax.p(t_now.get_value(), tilt_now()), radius=0.07,
                                           color=P.FG).set_z_index(5))
        inset = VGroup(equator, eq_lab, sun)

        self.play(FadeIn(ax), Create(target), FadeIn(target_lab), FadeIn(inset), FadeIn(plane),
                  FadeIn(plane_lab), run_time=1.0)
        cap = layout.say(self, "An inclined Planet Nine slowly tips the planets' plane.",
                         hold=False)
        self.add(tracer)
        self.play(Create(curves[1]), t_now.animate.set_value(age), FadeIn(head),
                  rate_func=lambda s: s, run_time=4.0)
        self.play(FadeOut(tracer), FadeIn(tags[1]), run_time=0.4)
        self.play(Create(curves[0]), Create(curves[2]), FadeIn(tags[0]), FadeIn(tags[2]),
                  run_time=1.4)
        cap = layout.say(self, "The steeper its orbit, the further the tilt gets.", cap)

        lone = ax.curve(nominal["t_gyr"], nominal["obliquity_deg"], P.BLUE, stroke_width=3.2)
        lo_t, hi_t = pub["nominal_tilt_deg"]
        lone_tag = layout.label(
            f"{nominal['mass_earth']:.0f} M⊕ at {nominal['a_au']:.0f} AU,\n"
            f"inclined {nominal['i9_deg']:.0f}°:  {nominal['final_obliquity_deg']:.1f}°\n"
            f"(paper: {lo_t:.0f}° to {hi_t:.0f}°)",
            font_size=16, color=P.BLUE, line_spacing=0.9)
        lone_tag.next_to(ax.p(age, nominal["final_obliquity_deg"]), RIGHT, buff=0.2)
        lone_tag.align_to(tags[0].get_bottom() + DOWN * 0.3, UP)
        self.play(Create(lone), FadeIn(lone_tag), run_time=1.4)
        cap = layout.say(
            self, f"Batygin and Brown's planet at {nominal['a_au']:.0f} AU falls short.", cap)

        # 2. the survey: inclination needed in every grid cell
        lo, hi = d["required_i_min_deg"], d["required_i_max_deg"]
        a_grid = d["a_grid_au"]
        used = {round(c["e"], 2) for s in d["surveys"] for c in s["cells"]}
        e_grid = [e for e in d["e_grid"] if round(e, 2) in used]
        panels = VGroup(*[
            survey_panel(s, a_grid, e_grid, lo, hi, show_e=(k == 0))
            for k, s in enumerate(d["surveys"])
        ]).arrange(RIGHT, buff=0.5, aligned_edge=DOWN)
        panels.move_to([0.3, 0.65, 0])
        xlab = layout.label("semi-major axis  (AU)", font_size=18)
        xlab.next_to(panels, DOWN, buff=0.15)
        ylab = layout.label("eccentricity", font_size=18).rotate(np.pi / 2)
        ylab.next_to(panels, LEFT, buff=0.15)

        bar = VGroup(*[
            Rectangle(width=0.18, height=0.24, stroke_width=0).set_fill(
                interpolate_color(ManimColor(P.TEAL), ManimColor(P.ORANGE), k / 11.0),
                opacity=0.85)
            for k in range(12)
        ]).arrange(RIGHT, buff=0)
        key = VGroup(
            layout.label(f"inclination needed:  {lo:.0f}°", font_size=16),
            bar,
            layout.label(f"{hi:.0f}°", font_size=16),
            Rectangle(width=0.32, height=0.24, stroke_width=0).set_fill(P.RED, opacity=0.3),
            layout.label(f"cannot reach {observed:.0f}° in {age:.1f} Gyr", font_size=16,
                         color=P.RED),
        ).arrange(RIGHT, buff=0.15)
        key[3].shift(RIGHT * 0.5)
        key[4].shift(RIGHT * 0.5)
        key.next_to(xlab, DOWN, buff=0.2)

        self.play(FadeOut(VGroup(ax, target, target_lab, curves, tags, head, lone, lone_tag,
                                 inset, plane, plane_lab)),
                  FadeOut(cap), FadeIn(panels[0]), FadeIn(xlab), FadeIn(ylab), FadeIn(key),
                  run_time=0.9)
        cap = layout.say(
            self, f"{d['cells_total']} orbits, each solved for the inclination that gives "
                  f"{observed:.0f}°.", hold=False)
        self.play(FadeIn(panels[1], lag_ratio=0.05), run_time=1.3)
        self.play(FadeIn(panels[2], lag_ratio=0.05), run_time=1.3)
        timing.hold_to_read(self, cap, settle=0.4, extra=-2.0)

        mass_of = [s["mass_earth"] for s in d["surveys"]]
        show_box = panels[mass_of.index(show["mass_earth"])].boxes[
            (show["a_au"], round(show["e"], 2))]
        nom_box = panels[mass_of.index(nominal["mass_earth"])].boxes[
            (nominal["a_au"], round(nominal["e"], 2))]
        ring_s = SurroundingRectangle(show_box, color=P.FG, buff=0.03, stroke_width=4)
        ring_n = SurroundingRectangle(nom_box, color=P.BLUE, buff=0.03, stroke_width=4)
        self.play(Create(ring_s), run_time=0.6)
        cap = layout.say(
            self, f"White box: the orbit we just integrated needs {show['required_i_deg']:.0f}°.",
            cap)
        self.play(Create(ring_n), run_time=0.6)
        cap = layout.say(
            self, f"Blue box: the {nominal['a_au']:.0f} AU planet never gets to "
                  f"{observed:.0f}°.", cap)
        self.play(FadeOut(cap), run_time=0.3)

        need_lo, need_hi = pub["required_i_deg"]
        layout.show_takeaway(
            self, f"A {observed:.0f}° solar tilt needs Planet Nine inclined {lo:.0f}° to "
                  f"{hi:.0f}° (paper: {need_lo:.0f}° to {need_hi:.0f}°).", settle=1.0)
