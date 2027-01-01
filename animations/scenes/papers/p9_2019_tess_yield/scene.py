"""Payne, Holman & Pál (2019) -- a TESS search for distant solar system objects:
yield estimates.

TESS stares at each sector for 27 days. A single 30-minute full-frame image
reaches only I ~ 18, but shifting ~1,300 of them along a trial orbit and adding
them up makes a slow mover pile up in one place while the noise averages down,
reaching I ~ 22. The yield note asks how much of the plausible Planet Nine box
that depth covers. Reproduced in p9-2019-tess-yield: the stacking law, the
brightness curves, the detectable fractions and the drift limit are the
crate's own (anim.json -> papers -> p9-2019-tess-yield).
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
    Polygon,
    Scene,
    Square,
    SurroundingRectangle,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper

CRATE = "p9-2019-tess-yield"


# Schematic frame contents for the shift-and-stack explainer: fixed star
# positions (frame units) and the mover's step per frame. Not data.
STARS = [(-0.45, 0.38), (0.28, 0.52), (0.5, -0.12), (-0.2, -0.45), (0.05, 0.05), (-0.55, -0.1)]
MOVER0, STEP = (-0.42, 0.2), (0.22, -0.1)


def _frame(k, size=2.0):
    box = Square(side_length=size, color=P.MUTED, stroke_width=1.5).set_fill("#16171f", 1.0)
    stars = VGroup(*[Dot([x * size / 1.4, y * size / 1.4, 0], radius=0.05, color=P.FG)
                     for x, y in STARS])
    mx, my = MOVER0[0] + k * STEP[0], MOVER0[1] + k * STEP[1]
    mover = Dot([mx * size / 1.4, my * size / 1.4, 0], radius=0.05, color=P.BLUE)
    mover.set_opacity(0.45)
    return VGroup(box, stars, mover)


def _readout(title, value, note, colour):
    """A boxed number with a readable title and comparison."""
    rows = [layout.label(title, font_size=17, color=P.FG, line_spacing=0.9),
            layout.label(value, font_size=28, color=colour, weight="BOLD"),
            layout.label(note, font_size=16, color=P.SUBTLE, line_spacing=0.9)]
    g = VGroup(*rows).arrange(DOWN, buff=0.12)
    box = SurroundingRectangle(g, color=colour, buff=0.18, corner_radius=0.08)
    box.set_fill(colour, opacity=0.06)
    return VGroup(box, g)


class TessYield2019(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        bx = d["box"]
        self.add(paper.scene_header(CRATE))

        # 1. the trick: shift the frames along the motion, then add them up
        n = 4
        frames = VGroup(*[_frame(k) for k in range(n)]).arrange(RIGHT, buff=0.45)
        frames.move_to(UP * 1.95)
        stamps = VGroup(*[layout.label(f"image {k + 1}", font_size=16, color=P.SUBTLE)
                          .next_to(frames[k], DOWN, buff=0.1) for k in range(n)])
        self.play(FadeIn(frames, lag_ratio=0.15), FadeIn(stamps), run_time=1.4)
        cap = layout.say(self, "In one TESS image a distant planet is lost in the noise")

        size = frames[0][0].width
        target = DOWN * 1.25 + LEFT * 1.8
        shifted = VGroup(*[f.copy() for f in frames])
        for f in shifted:
            f[0].set_fill(opacity=0.0).set_stroke(opacity=0.3)
            f[1].set_opacity(0.4)
        cap = layout.say(self, "Shift each image back along a trial orbit and add them up",
                         cap, hold=False)
        self.play(*[f.animate.move_to(target - k * np.array([STEP[0], STEP[1], 0]) * size / 1.4)
                    for k, f in enumerate(shifted)], run_time=2.4)
        stacked = Dot(shifted[0][2].get_center(), radius=0.09, color=P.BLUE)
        star_note = layout.label("the stars smear out", font_size=18, color=P.FG)
        star_note.next_to(shifted, RIGHT, buff=0.5).shift(UP * 0.25)
        p9_note = layout.label("the planet piles up", font_size=18, color=P.BLUE)
        p9_note.next_to(star_note, DOWN, buff=0.25, aligned_edge=LEFT)
        self.play(FadeIn(stacked, scale=2.0), FadeIn(star_note), FadeIn(p9_note), run_time=0.8)
        self.wait(0.8)
        self.play(FadeOut(VGroup(frames, stamps, shifted, stacked, star_note, p9_note, cap)),
                  run_time=0.4)

        # 2. how deep: noise falls as 1/sqrt(N)
        dv = d["depth_vs_frames"]
        lf, dep = np.array(dv["log_frames"]), np.array(dv["depth"])
        per_decade = float(np.interp(1.0, lf, dep) - dep[0])
        plot = Plot([1, 2000], [17.5, 23.0], [1, 10, 100, 1000], [18, 19, 20, 21, 22, 23],
                    "images stacked", "limiting magnitude I (deeper upward)", x_log=True,
                    centre=(0.35, 0.5), height=4.2)
        curve = plot.curve(10 ** lf, dep, P.PURPLE)
        t = ValueTracker(0.0)
        rider = always_redraw(lambda: Dot(
            plot.p(10 ** t.get_value(), float(np.interp(t.get_value(), lf, dep))), radius=0.08,
            color=P.GREEN))
        tag = always_redraw(lambda: layout.label(
            f"{10 ** t.get_value():,.0f} images: I = {np.interp(t.get_value(), lf, dep):.1f}",
            font_size=18, color=P.GREEN).move_to(plot.p(6, 21.0)))
        self.play(FadeIn(plot), Create(curve), FadeIn(rider), FadeIn(tag), run_time=1.2)
        cap = layout.say(
            self, f"Ten times the images reaches {per_decade:.2f} magnitudes fainter",
            hold=False)
        self.play(t.animate.set_value(float(np.log10(d["frames_per_sector"]))), run_time=3.0,
                  rate_func=lambda a: a)
        pub = plot.band(1, 2000, d["published_depth"] - d["published_depth_sigma"],
                        d["published_depth"] + d["published_depth_sigma"], P.FG, opacity=0.08)
        pub_lab = layout.label(
            f"paper: I = {d['published_depth']:.1f} ± {d['published_depth_sigma']:.1f}",
            font_size=17, color=P.FG)
        pub_lab.next_to(plot.p(1.3, d["published_depth"] + d["published_depth_sigma"]),
                        UP + RIGHT, buff=0.08)
        self.play(FadeIn(pub), FadeIn(pub_lab), run_time=0.6)
        cap = layout.say(
            self, f"From the paper's single-image depth, {d['frames_per_sector']:,.0f} images "
            f"stack to I = {d['stacked_depth']:.1f}", cap)
        self.play(FadeOut(VGroup(plot, curve, pub, pub_lab, rider, tag, cap)), run_time=0.4)

        # 3. is that deep enough for Planet Nine?
        dist = np.array(d["distance_au"])
        vlo, vhi = np.array(d["v_mass_lo"]), np.array(d["v_mass_hi"])
        mid = 0.5 * (vlo + vhi)
        deep = d["stacked_depth"]
        reach_lo, reach_hi = float(np.interp(deep, vlo, dist)), float(np.interp(deep, vhi, dist))
        plot2 = Plot([200, 1000], [24.0, 16.0], [200, 400, 600, 800, 1000],
                     [24, 22, 20, 18, 16], "distance from the Sun (AU)",
                     "reflected-light magnitude (brighter upward)", centre=(-1.2, 0.5),
                     width=8.4, height=4.2)
        pts = [plot2.p(x, y) for x, y in zip(dist, vhi)] + \
              [plot2.p(x, y) for x, y in zip(dist[::-1], vlo[::-1])]
        band = Polygon(*pts, stroke_width=0).set_fill(P.TEAL, opacity=0.45)
        band_lab = layout.label(
            f"Planet9, {bx['mass_lo']:.0f}-{bx['mass_hi']:.0f} Earth masses", font_size=17,
            color=P.TEAL)
        band_lab.next_to(plot2.p(400, 18.6), RIGHT, buff=0.0)
        depth_line = plot2.hline(deep, P.PURPLE)
        depth_lab = layout.label(f"one sector reaches I = {deep:.1f}", font_size=17,
                                 color=P.PURPLE)
        depth_lab.next_to(plot2.p(215, deep), DOWN, buff=0.12).align_to(plot2.p(215, 0), LEFT)
        self.play(FadeIn(plot2), FadeIn(band), FadeIn(band_lab), run_time=1.0)
        self.play(Create(depth_line), FadeIn(depth_lab), run_time=0.7)
        cap = layout.say(self, "Reflected sunlight fades as distance to the fourth power")

        # slide the planet outward along the computed band until it meets the limit
        x = ValueTracker(float(dist[0]))
        planet = always_redraw(lambda: Dot(
            plot2.p(x.get_value(), float(np.interp(x.get_value(), dist, mid))), radius=0.09,
            color=P.GREEN))
        self.play(FadeIn(planet), run_time=0.3)
        self.play(x.animate.set_value(float(np.interp(deep, mid, dist))), run_time=2.0)
        reach_lab = layout.label(f"{reach_lo:.0f}-{reach_hi:.0f} AU", font_size=17,
                                 color=P.GREEN)
        reach_lab.next_to(plot2.p(reach_hi, deep), UP + RIGHT, buff=0.1)
        self.play(FadeIn(reach_lab), run_time=0.3)
        cap = layout.say(
            self, f"It stays above the limit out to {reach_lo:.0f}-{reach_hi:.0f} AU", cap)

        lim = d["motion_limit_au"]
        wall = plot2.vline(lim, P.RED)
        beyond = plot2.band(lim, 1000, 24.0, 16.0, P.RED, opacity=0.12)
        wall_lab = layout.label(
            f"drift under {d['min_displacement_px']:.0f} pixels\nbeyond {lim:.0f} AU "
            f"(paper: {d['published_motion_limit_au']:.0f})", font_size=17, color=P.RED,
            line_spacing=0.9)
        wall_lab.next_to(plot2.p(lim, 16.0), DOWN + LEFT, buff=0.12)
        self.play(Create(wall), FadeIn(beyond), FadeIn(wall_lab), run_time=0.8)
        cap = layout.say(
            self, f"Farther out it barely moves in {d['sector_days']:.0f} days "
            "and looks like a star", cap)

        pbox = plot2.band(bx["distance_lo"], bx["distance_hi"], 24.0, 16.0, P.TEAL, opacity=0.08)
        frac = _readout(
            f"of the {bx['distance_lo']:.0f}-{bx['distance_hi']:.0f} AU\nbox within reach",
            f"{100 * d['detectable_fraction']:.0f}%",
            f"{100 * d['detectable_fraction_shallow']:.0f}-"
            f"{100 * d['detectable_fraction_deep']:.0f}% if the limit\nis "
            f"{d['published_depth_sigma']:.1f} mag off", P.TEAL)
        frac.to_edge(RIGHT, buff=0.45).align_to(plot2.p(0, 17.0), UP)
        self.play(FadeIn(pbox), run_time=0.6)
        self.play(FadeIn(frac), run_time=0.6)
        cap = layout.say(self, "A forecast, not a search: most of the box is within reach", cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"One TESS sector reaches I = {deep:.1f}: "
            f"{100 * d['detectable_fraction']:.0f}% of the Planet9 box.", settle=1.0)
