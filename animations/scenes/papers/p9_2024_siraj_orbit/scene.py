"""Siraj, Chyba & Tremaine (2024) -- orbit of a possible Planet X.

The first panel shows the crate's calibrated reduced model and its unchanged
mass discrepancy. The second checks the final Gaussian fit to the authors'
published simulation likelihoods; it does not rerun those simulations and is
not the graded result. All plotted quantities come from the Rust export.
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
from p9_manim import dataio, layout, paper, timing, widgets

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
        ps = d["paper_sample"]
        pub_lab = layout.label(
            f"calibration: {ps['n']} paper objects\n"
            f"beyond {ps['a_min']:.0f} AU\n"
            f"R = {ps['r_bar']:.2f} (dashed ridge)\npaper: {d['mass']:.1f} ± {d['mass_sigma']:.1f} M⊕\n"
            f"at {d['a']:.0f} ± {d['a_sigma']:.0f} AU", font_size=17, color=P.BLUE,
            weight="BOLD", line_spacing=0.9)
        pub_lab.next_to(here_lab, DOWN, buff=0.4, aligned_edge=LEFT)
        cap = layout.say(
            self, "In this calibrated model, a less aligned sample gives a lighter planet",
            cap, hold=False)
        self.play(Create(paper_line), FadeIn(pub), FadeIn(pub_lab), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0)
        self.play(FadeOut(VGroup(ax, labels, line, ridge_lab, cells, here, here_lab, paper_line,
                                 pub, pub_lab, cap)))

        # 2. verified post-processing, explicitly separate from the graded model
        fit = d["fit_step"]
        check = fit["check"]
        mean = check["mean"]
        ax2, labels2 = widgets.labeled_axes(
            [fit["a_range"][0], fit["a_range"][1], 50], [0, fit["mass_max"], 2],
            x_label="simulation's semi-major axis (AU)", y_label="mass (Earth masses)",
            y_rotate=True, numbers=True, x_length=6.8, y_length=3.4, shift_down=-0.5)
        VGroup(ax2, labels2).shift(LEFT * 2.5)
        weights = check["normalized_weights"]
        top_weight = max(weights)
        samples = VGroup(*[
            Dot(ax2.c2p(row[1], row[0]), radius=0.025 + 0.055 * np.sqrt(w / top_weight),
                color=P.SUBTLE).set_opacity(0.3 + 0.7 * w / top_weight)
            for row, w in zip(check["points"], weights)])
        sample_label = layout.label(
            f"{check['n_simulations']} published simulation likelihoods", font_size=18,
            color=P.SUBTLE).move_to([-2.5, 2.7, 0])
        spread = widgets.curve(ax2, [p["a"] for p in fit["spread"]],
                               [p["mass"] for p in fit["spread"]], color=P.TEAL)
        centre = Dot(ax2.c2p(mean[1], mean[0]), radius=0.09, color=P.TEAL)
        heading = layout.label("Final fitting step only", font_size=21,
                               color=P.TEAL, weight="BOLD").move_to([4.1, 2.6, 0])
        values = VGroup(
            layout.label(f"mass: {mean[0]:.2f} M⊕   |   paper: {d['mass']:.1f}", font_size=19),
            layout.label(f"a: {mean[1]:.0f} AU   |   paper: {d['a']:.0f}", font_size=19),
            layout.label(f"e: {mean[2]:.3f}   |   paper: {d['e']:.2f}", font_size=19),
            layout.label(f"i: {mean[3]:.2f}°   |   paper: {d['i']:.1f}°", font_size=19),
        ).arrange(DOWN, buff=0.28, aligned_edge=LEFT).move_to([4.1, 1.05, 0])
        residual = layout.label(
            f"mean squared log-likelihood residual\n"
            f"{check['mse_log10']:.3f} here   |   paper: {fit['published_mse']:.2f}",
            font_size=17, color=P.SUBTLE, line_spacing=0.9).move_to([4.1, -0.85, 0])
        self.play(Create(ax2), FadeIn(labels2), FadeIn(sample_label), FadeIn(heading))
        cap = layout.say(self, "The published simulations let us check the final fitting step",
                         hold=False)
        self.play(FadeIn(samples, lag_ratio=0.02), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0.1)
        cap = layout.say(self, f"Re-fitting those likelihoods gives {mean[0]:.2f} Earth masses",
                         cap, hold=False)
        self.play(Create(spread), FadeIn(centre), FadeIn(values), FadeIn(residual), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.1)
        cap = layout.say(self, "This verifies the fit step, without rerunning the orbital simulations",
                         cap, hold=False)
        self.play(Indicate(heading, scale_factor=1.02))
        timing.hold_to_read(self, cap, settle=0.1)
        cap = layout.say(self, f"Our calibrated mass estimate stays {d['map_mass']:.2f} versus "
                         f"{d['mass']:.1f} Earth masses", cap)
        self.play(FadeOut(cap))
        layout.show_takeaway(self, "The fit step is verified; the calibrated mass model still misses.",
                             settle=1.0)
