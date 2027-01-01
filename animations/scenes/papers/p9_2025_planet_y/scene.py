"""Siraj, Chyba & Tremaine (2025) -- the mean plane of the distant Kuiper belt.

Each distant orbit's plane wobbles (its pole precesses) around a local
"forced" plane, so the average plane of many orbits is that forced plane. With
only the known planets it is the invariable plane at every distance. The paper
measures the mean plane bin by bin and finds it tilted by about 15 degrees at
80-200 AU but flat at 50-80 AU, and shows a Mercury-to-Earth-mass planet at
100-200 AU could hold such a warp. The scene draws the crate's forced-plane
profiles and its (mass, distance) maps of the tilt each bin would carry.
Data: anim.json -> papers -> p9-2025-planet-y.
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
    LaggedStart,
    Line,
    Polygon,
    Rectangle,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
    linear,
)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2025-planet-y"


def rect(a, b, color, opacity):
    return Polygon(a, [b[0], a[1], 0], b, [a[0], b[1], 0], stroke_width=0).set_fill(
        color, opacity=opacity)


def au_span(b):
    return f"{b['lo_au']:.0f}–{b['hi_au']:.0f} AU"


class TiltMap(VGroup):
    """A (log mass) x (semi-major axis) grid of cells shaded by tilt."""

    def __init__(self, masses, axes_au, tilts, vmax, width=4.4, height=3.0):
        super().__init__()
        self.lm = np.log10(masses)
        self.a = np.asarray(axes_au)
        self.w, self.h = width, height
        dl = self.lm[1] - self.lm[0]
        da = self.a[1] - self.a[0]
        self.l0, self.l1 = self.lm[0] - dl / 2, self.lm[-1] + dl / 2
        self.a0, self.a1 = self.a[0] - da / 2, self.a[-1] + da / 2
        vals = np.asarray(tilts).reshape(len(self.a), len(self.lm))
        frame = Rectangle(width=width, height=height, color=P.MUTED, stroke_width=1.2)
        frame.move_to([width / 2, height / 2, 0])
        self.frame = frame
        self.cells = VGroup()
        for iy, a in enumerate(self.a):
            for ix, lm in enumerate(self.lm):
                f = min(vals[iy, ix] / vmax, 1.0)
                self.cells.add(rect(self.p(10 ** (lm - dl / 2), a - da / 2),
                                    self.p(10 ** (lm + dl / 2), a + da / 2), P.ORANGE,
                                    0.05 + 0.85 * f))
        self.add(self.cells, frame)

    def p(self, m, a):
        x = (np.log10(m) - self.l0) / (self.l1 - self.l0) * self.w
        y = (a - self.a0) / (self.a1 - self.a0) * self.h
        return np.array([x, y, 0.0]) + self.frame.get_corner(DOWN + LEFT)


class PlanetY2025(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pub = d["published"]
        earth = d["profiles"][-1]
        inner_bin, warp_bin = d["bins"][0], d["bins"][1]
        tilt = d["warp_bin_tilt_earth_deg"]
        measurements = pub["bin_measurements"]
        warp_measurement = next(b for b in measurements
                                if b["lo_au"] == warp_bin["lo_au"] and b["hi_au"] == warp_bin["hi_au"])
        warp = warp_measurement["tilt_deg"]

        self.add(paper.scene_header(CRATE))

        # 1. mechanism: orbit poles circle a forced pole; their average is the mean plane
        c = np.array([-3.0, 0.2, 0.0])
        k = 2.5 / 20.0  # scene units per degree of tilt
        ring = VGroup(*[Circle(radius=r * k, color=P.MUTED, stroke_width=1).move_to(c)
                        .set_stroke(opacity=0.6) for r in (10, 20)])
        ring_lab = VGroup(*[layout.label(f"{r}°", font_size=16, color=P.SUBTLE)
                            .next_to(c + DOWN * r * k, DOWN + RIGHT, buff=0.04) for r in (10, 20)])
        cross = VGroup(Line(c + LEFT * 2.6, c + RIGHT * 2.6, color=P.MUTED, stroke_width=1),
                       Line(c + DOWN * 2.6, c + UP * 2.6, color=P.MUTED, stroke_width=1)
                       ).set_stroke(opacity=0.4)
        shift = ValueTracker(0.0)
        t = ValueTracker(0.0)
        # sketch radii, kept inside the 10° ring so no pole runs over its label
        free = [2.5, 4.0, 5.5, 7.0, 8.0, 5.0, 3.5]
        rates = [1.0, 0.8, 0.65, 0.55, 0.45, 0.7, 0.9]
        phase = np.linspace(0, 2 * np.pi, len(free), endpoint=False)

        def forced():
            return c + RIGHT * shift.get_value() * k

        def poles():
            g = VGroup()
            f = forced()
            for r, w, ph in zip(free, rates, phase):
                ang = ph + w * t.get_value()
                g.add(Circle(radius=r * k, color=P.GREEN, stroke_width=0.8).move_to(f)
                      .set_stroke(opacity=0.25))
                g.add(Dot(f + r * k * np.array([np.cos(ang), np.sin(ang), 0]), radius=0.06,
                          color=P.GREEN))
            g.add(Line(c, f, color=P.ORANGE, stroke_width=3))
            g.add(Dot(f, radius=0.09, color=P.ORANGE).set_z_index(3))
            return g

        live = always_redraw(poles)
        # the name rides above the widest circle, clear of every dot
        mean_lab = layout.label("mean plane", font_size=18, color=P.ORANGE)
        mean_lab.add_updater(lambda m: m.move_to(forced() + UP * (max(free) * k + 0.28)))
        legend = VGroup(
            VGroup(Dot(radius=0.07, color=P.GREEN),
                   layout.label("the pole of one distant orbit", font_size=18, color=P.GREEN)
                   ).arrange(RIGHT, buff=0.2),
            VGroup(Dot(radius=0.09, color=P.ORANGE),
                   layout.label("the pole they circle: the mean plane", font_size=18,
                                color=P.ORANGE)).arrange(RIGHT, buff=0.2),
            layout.label("a sketch of the mechanism, not real orbits", font_size=16,
                         color=P.SUBTLE),
        ).arrange(DOWN, buff=0.28, aligned_edge=LEFT).move_to([3.35, 0.9, 0])
        home = layout.label("planets' pole", font_size=16, color=P.FG)
        home.next_to(c, DOWN + LEFT, buff=0.1)

        self.play(FadeIn(ring), FadeIn(ring_lab), FadeIn(cross), FadeIn(live), FadeIn(mean_lab),
                  FadeIn(legend), run_time=0.8)
        cap = layout.say(self, "Left alone, the belt's mean plane is the planets' plane",
                         hold=False)
        self.play(t.animate.set_value(4.0), run_time=3.4, rate_func=linear)
        cap = layout.say(
            self, f"A tilted Earth-mass planet at {earth['a_au']:.0f} AU would pull it "
            f"{tilt:.0f}° aside", cap, hold=False)
        self.play(shift.animate.set_value(tilt), t.animate.set_value(7.0), run_time=2.6,
                  rate_func=linear)
        self.play(t.animate.set_value(9.4), FadeIn(home), run_time=2.0, rate_func=linear)

        # 2. computed: the forced tilt against distance, and the paper's bins
        ag = np.array(d["a_grid_au"])
        top = 16
        plot = Plot((0, 400), (0, top), [0, 100, 200, 300, 400], [0, 4, 8, 12, 16],
                    "orbit size  (semi-major axis, AU)", "tilt of the mean plane",
                    width=8.6, height=3.6, centre=(-0.7, 0.35), y_fmt="{:g}°")
        bins, bin_tags = VGroup(), VGroup()
        bin_notes = ["uncertain", f"paper: {100 * pub['confidence'][0]['confidence']:.0f}% confidence",
                     "no significant tilt"]
        for b, note in zip(d["bins"], bin_notes):
            col = P.GREEN if b["warped"] else P.SUBTLE
            bins.add(plot.band(b["lo_au"], b["hi_au"], 0, top, col,
                               opacity=0.16 if b["warped"] else 0.07))
            bin_tags.add(layout.label(note, font_size=16, color=col)
                         .next_to(plot.p(0.5 * (b["lo_au"] + b["hi_au"]), top), UP, buff=0.12))
        # The inner bin is narrow; stagger its label above the confidence label.
        bin_tags[0].shift(UP * 0.4)
        # Only non-null published values become marks; quiet bins are not zero measurements.
        meas = VGroup(*[Line(plot.p(b["lo_au"], b["tilt_deg"]),
                             plot.p(b["hi_au"], b["tilt_deg"]), color=P.GREEN, stroke_width=6)
                        for b in measurements[:3] if b["tilt_deg"] is not None])
        meas_lab = layout.label(f"paper: ≈{warp:.0f}°", font_size=18, color=P.GREEN)
        meas_lab.next_to(plot.p(warp_bin["hi_au"], warp), RIGHT, buff=0.15)
        cols = [P.SUBTLE, P.TEAL, P.ORANGE]
        curves, tags = VGroup(), VGroup()
        for prof, col in zip(d["profiles"], cols):
            curves.add(plot.curve(ag, prof["tilt_deg"], col))
            tags.add(layout.label(f"{prof['mass_earth']:g} M⊕", font_size=16, color=col)
                     .next_to(plot.p(ag[-1], prof["tilt_deg"][-1]), RIGHT, buff=0.12))
        py = Dot(plot.p(earth["a_au"], 0), radius=0.1, color=P.TEAL).set_z_index(4)

        mean_lab.clear_updaters()
        self.play(LaggedStart(
            FadeOut(VGroup(ring, ring_lab, cross, live, mean_lab, legend, home)),
            AnimationGroupIn(plot, bins, bin_tags), lag_ratio=0.5), run_time=1.1)
        cap = layout.say(
            self, f"Paper: about {warp:.0f}° at {au_span(warp_bin)}; no significant tilt inside.", cap, hold=False)
        self.play(Create(meas), FadeIn(meas_lab), run_time=0.9)
        self.wait(2.6)
        cap = layout.say(
            self, f"Add a planet at {earth['a_au']:.0f} AU, tilted "
            f"{d['i_planet_deg']:.0f}°, in three masses", cap, hold=False)
        self.play(FadeIn(py), run_time=0.4)
        self.play(*[Create(cv) for cv in curves], run_time=2.4)
        self.play(FadeIn(tags), run_time=0.4)
        avg, avg_labs = VGroup(), VGroup()
        for b, v in zip(d["bins"][:2], earth["bin_tilt_deg"][:2]):
            avg.add(Line(plot.p(b["lo_au"], v), plot.p(b["hi_au"], v), color=P.ORANGE,
                         stroke_width=6))
        avg_labs.add(layout.label(f"{earth['bin_tilt_deg'][0]:.1f}°", font_size=18,
                                  color=P.ORANGE, weight="BOLD")
                     .next_to(plot.p(0.5 * (inner_bin["lo_au"] + inner_bin["hi_au"]),
                                     earth["bin_tilt_deg"][0]), UP, buff=0.14))
        avg_labs.add(layout.label(f"{tilt:.0f}°", font_size=18, color=P.ORANGE, weight="BOLD")
                     .next_to(plot.p(warp_bin["lo_au"], tilt), LEFT, buff=0.12))
        cap = layout.say(
            self, f"One Earth mass tilts that bin by {tilt:.0f}°; paper: about {warp:.0f}°.", cap, hold=False)
        self.play(LaggedStart(*[Create(a) for a in avg], lag_ratio=0.5), FadeIn(avg_labs),
                  run_time=1.4)
        self.wait(2.4)

        # 3. computed: which planets warp 80-200 AU yet leave 50-80 AU flat?
        mp = d["map"]
        left = TiltMap(mp["mass_earth"], mp["a_au"], mp["warp_bin_tilt_deg"], warp)
        right = TiltMap(mp["mass_earth"], mp["a_au"], mp["inner_bin_tilt_deg"], warp)
        left.move_to([-3.1, 0.7, 0])
        right.move_to([3.3, 0.7, 0])

        def furniture(m, b, measured):
            title = VGroup(
                layout.label(f"tilt forced at {au_span(b)}", font_size=18, weight="BOLD"),
                layout.label(measured, font_size=16, color=P.GREEN),
            ).arrange(DOWN, buff=0.08).next_to(m.frame, UP, buff=0.14)
            g = VGroup(title)
            for mass, name in zip(pub["mass_range_earth"], ("Mercury", "Earth")):
                at = m.p(mass, m.a0)
                g.add(Line(at, at + DOWN * 0.08, color=P.MUTED, stroke_width=1.2))
                g.add(layout.label(name, font_size=16, color=P.SUBTLE).next_to(at, DOWN, buff=0.12))
            for a in (100, 200, 300):
                at = m.p(10 ** m.l0, a)
                g.add(Line(at, at + LEFT * 0.08, color=P.MUTED, stroke_width=1.2))
                g.add(layout.label(f"{a}", font_size=16, color=P.SUBTLE).next_to(at, LEFT, buff=0.1))
            g.add(layout.label("planet mass", font_size=17).next_to(m.frame, DOWN, buff=0.55))
            lo, hi = pub["mass_range_earth"]
            alo, ahi = pub["a_range_au"]
            box = Polygon(m.p(lo, alo), m.p(hi, alo), m.p(hi, ahi), m.p(lo, ahi),
                          color=P.TEAL, stroke_width=3)
            return g, box

        fl, box_l = furniture(left, warp_bin, f"paper: approximately {warp:.0f}°")
        fr, box_r = furniture(right, inner_bin, "paper: no significant tilt")
        ylab = layout.label("planet distance  (AU)", font_size=17).rotate(np.pi / 2)
        ylab.next_to(left.frame, LEFT, buff=0.7)
        swatches = VGroup()
        for v in (0, 5, 10, 15):
            sq = rect([0, 0, 0], [0.34, 0.24, 0], P.ORANGE, 0.05 + 0.85 * min(v / warp, 1.0))
            sq.set_stroke(P.MUTED, width=1)
            swatches.add(VGroup(sq, layout.label(f"{v}°", font_size=16, color=P.SUBTLE)
                                .next_to(sq, RIGHT, buff=0.08)))
        swatches.arrange(RIGHT, buff=0.25)
        key = VGroup(layout.label("tilt", font_size=16, color=P.SUBTLE), swatches,
                     layout.label("box: the paper's planets", font_size=16, color=P.TEAL)
                     ).arrange(RIGHT, buff=0.3)
        key[2].shift(RIGHT * 0.4)
        key.move_to([0.1, -2.1, 0])

        self.play(LaggedStart(
            FadeOut(VGroup(plot, bins, bin_tags, meas, meas_lab, curves, tags, py, avg,
                           avg_labs)),
            AnimationGroupIn(left.frame, right.frame, fl, fr, ylab, key[:2]),
            lag_ratio=0.5), run_time=1.1)
        cap = layout.say(self, "Now try every mass and distance: brighter means more tilt", cap,
                         hold=False)
        self.play(FadeIn(left.cells, lag_ratio=0.02), FadeIn(right.cells, lag_ratio=0.02),
                  run_time=2.4)
        self.wait(0.8)
        cap = layout.say(self, "The paper's planets are small and close: not Planet9", cap,
                         hold=False)
        self.play(Create(box_l), Create(box_r), FadeIn(key[2]), run_time=1.0)
        self.wait(2.4)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"A fit to {d['measured_n']} newer orbits gives {d['measured_tilt_deg']:.0f}°; "
            "the original measurement remains unverified.", settle=1.2)


def AnimationGroupIn(*mobjects):
    """Fade several mobjects in as one animation, for use inside a LaggedStart."""
    return FadeIn(VGroup(*mobjects))
