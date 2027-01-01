"""Siraj, Chyba & Tremaine (2024) -- orbit of a possible Planet X.

An independent fit of the unseen planet from the apsidal confinement of distant
objects on long-term stable orbits. Reproduced in p9-2024-siraj-orbit as a
mass-distance posterior: the confinement strength fixes m / a^3 and a prior on
the semi-major axis breaks the degeneracy. The posterior map, the ridges, the
best fit from the workspace's 10-object sample and the tensions shown are the
crate's own (anim.json -> papers -> p9-2024-siraj-orbit).
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    Create,
    DashedVMobject,
    Dot,
    FadeIn,
    FadeOut,
    Indicate,
    Line,
    Polygon,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, timing, widgets

CRATE = "p9-2024-siraj-orbit"


def density_cells(ax, xs, ys, values, color, max_opacity=0.8, floor=0.04):
    """A gridded map (row-major, y rows by x columns) as translucent cells."""
    vals = np.asarray(values, dtype=float).reshape(len(ys), len(xs))
    dx, dy = xs[1] - xs[0], ys[1] - ys[0]
    g = VGroup()
    for iy, y in enumerate(ys):
        for ix, x in enumerate(xs):
            f = vals[iy, ix]
            if f < floor:
                continue
            a, b = ax.c2p(x - dx / 2, y - dy / 2), ax.c2p(x + dx / 2, y + dy / 2)
            cell = Polygon(a, [b[0], a[1], 0], b, [a[0], b[1], 0], stroke_width=0)
            g.add(cell.set_fill(color, opacity=max_opacity * min(f, 1.0)))
    return g


def clipped_curve(ax, xs, ys, y_max, color, stroke_width=3.0):
    pts = [(x, y) for x, y in zip(xs, ys) if y <= y_max]
    return widgets.curve(ax, [p[0] for p in pts], [p[1] for p in pts], color=color,
                         stroke_width=stroke_width)


def error_cross(ax, x, sx, y, sy, color):
    return VGroup(
        Line(ax.c2p(x - sx, y), ax.c2p(x + sx, y), color=color, stroke_width=3),
        Line(ax.c2p(x, y - sy), ax.c2p(x, y + sy), color=color, stroke_width=3),
        Dot(ax.c2p(x, y), radius=0.08, color=color),
    ).set_z_index(4)


class SirajOrbit2024(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        bb = d["bb21"]
        grid, ridge = d["grid"], d["ridge"]

        self.add(paper.scene_header(CRATE))

        # 1. the mass-distance plane
        m_top = 14
        ax, labels = widgets.labeled_axes(
            [150, 650, 100], [0, m_top, 2], x_label="semi-major axis of the planet (AU)",
            y_label="mass (Earth masses)", y_rotate=True, numbers=True,
            x_length=7.0, y_length=4.3, shift_down=-0.35)
        VGroup(ax, labels).shift(LEFT * 2.3)
        line = clipped_curve(ax, ridge["a"], ridge["mass"], m_top, P.ORANGE)
        ridge_lab = layout.label(
            f"confinement of the {d['n_sample']}-object sample\n"
            f"alignment strength R = {d['r_bar']:.2f}", font_size=17, color=P.ORANGE,
            line_spacing=0.9)
        ridge_lab.move_to([4.5, 2.2, 0])
        self.play(Create(ax), FadeIn(labels))
        cap = layout.say(
            self, "How tightly the orbits are confined fixes one thing: mass over distance cubed",
            hold=False)
        self.play(Create(line), FadeIn(ridge_lab), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0.3)

        cells = density_cells(ax, grid["a"], grid["mass"], grid["density"], P.TEAL)
        here = Dot(ax.c2p(d["map_a"], d["map_mass"]), radius=0.09, color=P.GREEN).set_z_index(5)
        here_lab = layout.label(
            f"calibrated estimate here\n{d['map_mass']:.1f} M⊕ at {d['map_a']:.0f} AU", font_size=17,
            color=P.GREEN, weight="BOLD", line_spacing=0.9)
        here_lab.next_to(ridge_lab, DOWN, buff=0.4, aligned_edge=LEFT)
        cap = layout.say(
            self, f"Our distance prior, {d['a_prior']:.0f} ± {d['a_prior_sigma']:.0f} AU, "
                  "picks a point on that ridge", cap, hold=False)
        self.play(FadeIn(cells, lag_ratio=0.002), run_time=1.4)
        self.play(FadeIn(here), FadeIn(here_lab))
        timing.hold_to_read(self, cap, settle=0.3)

        paper_line = DashedVMobject(
            clipped_curve(ax, ridge["a"], ridge["mass_paper_sample"], m_top, P.BLUE, 2.2),
            num_dashes=40)
        pub = error_cross(ax, d["a"], d["a_sigma"], d["mass"], d["mass_sigma"], P.BLUE)
        old = error_cross(ax, bb["a"], bb["a_sigma"], bb["mass"], bb["mass_sigma"], P.FG)
        ps = d["paper_sample"]
        pub_lab = layout.label(
            f"paper: {ps['n']} stable objects\n"
            f"beyond {ps['a_min']:.0f} AU\n"
            f"R = {ps['r_bar']:.2f} (dashed ridge)\n{d['mass']:.1f} ± {d['mass_sigma']:.1f} M⊕ "
            f"at {d['a']:.0f} ± {d['a_sigma']:.0f} AU", font_size=17, color=P.BLUE,
            weight="BOLD", line_spacing=0.9)
        pub_lab.next_to(here_lab, DOWN, buff=0.4, aligned_edge=LEFT)
        old_lab = layout.label(
            f"Brown & Batygin (2021)\n{bb['mass']:.1f} M⊕ at {bb['a']:.0f} AU", font_size=17,
            color=P.FG, line_spacing=0.9)
        old_lab.next_to(pub_lab, DOWN, buff=0.4, aligned_edge=LEFT)
        cap = layout.say(
            self, "In this calibrated model, a less aligned sample gives a lighter planet",
            cap, hold=False)
        self.play(Create(paper_line), FadeIn(pub), FadeIn(pub_lab), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0)
        cap = layout.say(self, "The 2021 fit by Brown and Batygin sat heavier and farther out",
                         cap, hold=False)
        self.play(FadeIn(old), FadeIn(old_lab))
        timing.hold_to_read(self, cap, settle=0.3)
        self.play(FadeOut(VGroup(ax, labels, line, ridge_lab, cells, here, here_lab, paper_line,
                                 pub, old, pub_lab, old_lab, cap)))

        # 2. two different planets
        s = 0.0058
        c_top = np.array([-3.5, 0.45, 0.0])
        sun = orbits.sun(radius=0.07).move_to(c_top)
        nep = orbits.ellipse_orbit(30.0 * s, 0.0, color=P.MUTED, stroke_width=1.2).shift(c_top)
        # Neither fit's orbital orientation is exported, so both ellipses share
        # one perihelion direction: the top view compares size and shape only.
        o_old = DashedVMobject(
            orbits.ellipse_orbit(bb["a"] * s, bb["e"], color=P.FG, varpi=np.pi,
                                 stroke_width=2.4).shift(c_top), num_dashes=70)
        o_new = orbits.ellipse_orbit(d["a"] * s, d["e"], color=P.BLUE, varpi=np.pi,
                                     stroke_width=3.5).shift(c_top)
        q_old = c_top + orbits.orbit_point(bb["a"] * s, bb["e"], 0.0, np.pi)
        q_new = c_top + orbits.orbit_point(d["a"] * s, d["e"], 0.0, np.pi)
        top_old = VGroup(Dot(q_old, radius=0.08, color=P.FG),
                         layout.label("2021", font_size=18, color=P.FG, weight="BOLD")
                         .next_to(q_old, LEFT, buff=0.15))
        top_new = VGroup(Dot(q_new, radius=0.09, color=P.BLUE),
                         layout.label("2024", font_size=18, color=P.BLUE, weight="BOLD")
                         .next_to(q_new, RIGHT, buff=0.15))
        top_title = layout.label("from above", font_size=17, color=P.FG)
        top_title.move_to([-3.0, 2.85, 0])

        s2 = 0.0125
        c_side = np.array([1.2, -0.9, 0.0])
        ecl = Line(c_side, c_side + RIGHT * 5.4, color=P.ORANGE, stroke_width=1.6)
        ecl_lab = layout.label("plane of the known planets", font_size=16, color=P.ORANGE)
        ecl_lab.next_to(ecl, DOWN, buff=0.12)

        def tilted(a, i_deg, color, width, dashed):
            t = np.deg2rad(i_deg)
            tip = c_side + a * s2 * np.array([np.cos(t), np.sin(t), 0.0])
            line = Line(c_side, tip, color=color, stroke_width=width)
            return VGroup(DashedVMobject(line, num_dashes=24) if dashed else line,
                          Dot(tip, radius=0.08, color=color))

        side_old = tilted(bb["a"], bb["i"], P.FG, 2.4, True)
        side_new = tilted(d["a"], d["i"], P.BLUE, 3.5, False)
        side_sun = orbits.sun(radius=0.07).move_to(c_side)
        side_title = layout.label("from the side", font_size=17, color=P.FG)
        side_title.move_to([3.9, 2.85, 0])
        old_tag = layout.label(
            f"2021, Brown & Batygin (dashed)\n{bb['mass']:.1f} M⊕,  a = {bb['a']:.0f} AU,  "
            f"e = {bb['e']:.2f},  i = {bb['i']:.0f}°", font_size=17, color=P.FG,
            line_spacing=0.9)
        old_tag.move_to([3.9, 2.0, 0])
        new_tag = layout.label(
            f"2024, Siraj, Chyba & Tremaine\n{d['mass']:.1f} M⊕,  a = {d['a']:.0f} AU,  "
            f"e = {d['e']:.2f},  i = {d['i']:.1f}°", font_size=17, color=P.BLUE, weight="BOLD",
            line_spacing=0.9)
        new_tag.move_to([3.9, 1.05, 0])
        self.play(FadeIn(VGroup(sun, nep, top_title, side_sun, ecl, ecl_lab, side_title)))
        cap = layout.say(self, "The 2021 planet: wider and tilted further from the planets",
                         hold=False)
        self.play(Create(o_old), FadeIn(top_old), Create(side_old[0]), FadeIn(side_old[1]),
                  FadeIn(old_tag), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0)
        cap = layout.say(self, "This paper's planet: closer, lighter and flatter",
                         cap, hold=False)
        self.play(Create(o_new), FadeIn(top_new), Create(side_new[0]), FadeIn(side_new[1]),
                  FadeIn(new_tag), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0)

        cap = layout.say(
            self, f"Paper: only {100 * d['paper_bb21_overlap']:.2f}% of 2021's predicted orbits "
                  "fall within 1σ of this one", cap, hold=False)
        self.play(o_old.animate.set_stroke(opacity=0.45), top_old[0].animate.set_opacity(0.45),
                  side_old.animate.set_opacity(0.45), Indicate(o_new, color=P.BLUE, scale_factor=1.04),
                  run_time=1.2)
        timing.hold_to_read(self, cap, settle=0)
        self.play(FadeOut(cap))

        layout.show_takeaway(
            self, f"A lighter, closer, flatter planet: {d['mass']:.1f} Earth masses at "
                  f"{d['a']:.0f} AU, tilted {d['i']:.0f}°.", settle=1.5)
