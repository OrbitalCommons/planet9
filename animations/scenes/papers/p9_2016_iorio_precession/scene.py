"""Iorio (arXiv:1512.05288) -- where along its orbit can the planet be?

Saturn's perihelion is pinned by Cassini ranging to a fraction of a
milliarcsecond per century. A distant planet's tide makes that perihelion
precess at a rate that falls as the cube of the planet's distance, so the bound
on Saturn's supplementary precession says how far along its eccentric orbit the
planet must currently be.

Everything drawn comes from anim.json -> papers -> p9-2016-iorio-precession:
the per-planet rates and bounds, Saturn's rate against true anomaly (the
crate's quadrupole rate for a body parked at the distance r(f)), and the
true anomalies where that rate crosses Saturn's bound.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    Line,
    Polygon,
    Scene,
    VGroup,
    ValueTracker,
    VMobject,
    always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, widgets
from p9_manim.plot import Plot

CRATE = "p9-2016-iorio-precession"

# One lap of the planet round its orbit, in seconds of film.
LAP_SECONDS = 8.0


def decade_label(k):
    return {-4: "0.0001", -3: "0.001", -2: "0.01", -1: "0.1", 0: "1", 1: "10", 2: "100"}[k]


def orbit_arc(a, e, f0, f1, color, stroke_width=5.0, n=90):
    """The part of a Kepler ellipse between true anomalies f0 and f1 (degrees)."""
    m = VMobject(color=color, stroke_width=stroke_width)
    m.set_points_as_corners([orbits.orbit_point(a, e, np.radians(f))
                             for f in np.linspace(f0, f1, n)])
    return m


class Iorio2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        orbit = d["orbit"]
        planets = d["planets"]
        sat = d["saturn"]
        f_lo, f_hi = d["allowed_from_deg"], d["allowed_to_deg"]
        pub = d["published"]

        self.add(paper.scene_header(CRATE))

        # 1. which planet can feel it: predicted precession against the bound
        lo, hi = -4, 2
        ax = widgets.axes([0, len(planets), 1], [lo, hi, 1], x_length=7.6, y_length=4.5,
                          shift_down=-0.25)
        ax.shift(LEFT * 1.5)
        ax.x_axis.set_opacity(0)
        ax.y_axis.set_opacity(0)
        frame = VGroup(Line(ax.c2p(0, lo), ax.c2p(len(planets), lo)),
                       Line(ax.c2p(0, lo), ax.c2p(0, hi))).set_stroke(P.MUTED, width=2)
        furniture = VGroup(frame)
        for k in range(lo, hi + 1):
            at = ax.c2p(0, k)
            furniture.add(Line(at, at + LEFT * 0.08, color=P.MUTED, stroke_width=1.5))
            furniture.add(layout.label(decade_label(k), font_size=17, color=P.SUBTLE)
                          .next_to(at, LEFT, buff=0.14))
        ylab = layout.label("perihelion drift  (mas per century)", font_size=17)
        ylab.rotate(np.pi / 2).move_to(ax.c2p(0, 0.5 * (lo + hi)) + LEFT * 1.25)
        furniture.add(ylab)

        names, bars, bounds = VGroup(), VGroup(), VGroup()
        for k, pl in enumerate(planets):
            x = k + 0.5
            names.add(layout.label(pl["name"], font_size=17).next_to(ax.c2p(x, lo), DOWN, buff=0.16))
            y0 = np.log10(pl["rate_aphelion_mas_cy"])
            y1 = np.log10(pl["rate_perihelion_mas_cy"])
            bar = Line(ax.c2p(x, y0), ax.c2p(x, y1), color=P.ORANGE, stroke_width=9)
            mean = Dot(ax.c2p(x, np.log10(pl["rate_averaged_mas_cy"])), radius=0.07,
                       color=P.FG).set_z_index(3)
            bars.add(VGroup(bar, mean))
            yb = np.log10(pl["bound_mas_cy"])
            bounds.add(Line(ax.c2p(x - 0.32, yb), ax.c2p(x + 0.32, yb), color=P.RED,
                            stroke_width=4))

        key = VGroup(
            VGroup(Line(LEFT * 0.2, RIGHT * 0.2, color=P.ORANGE, stroke_width=9),
                   layout.label("drift the planet causes,\nfrom its aphelion to\nits perihelion",
                                font_size=16, color=P.ORANGE, line_spacing=0.9)
                   ).arrange(RIGHT, buff=0.18),
            VGroup(Dot(radius=0.07, color=P.FG),
                   layout.label("orbit average", font_size=16)).arrange(RIGHT, buff=0.18),
            VGroup(Line(LEFT * 0.2, RIGHT * 0.2, color=P.RED, stroke_width=4),
                   layout.label("largest drift the\nmeasurements allow", font_size=16,
                                color=P.RED, line_spacing=0.9)).arrange(RIGHT, buff=0.18),
        ).arrange(DOWN, buff=0.28, aligned_edge=LEFT)
        key.next_to(ax, RIGHT, buff=0.45).shift(UP * 0.9)

        self.play(FadeIn(furniture), FadeIn(names), run_time=0.8)
        self.play(FadeIn(bars, lag_ratio=0.15), FadeIn(key[0]), FadeIn(key[1]), run_time=1.2)
        cap = layout.say(
            self, f"A {orbit['mass_earth']:.0f} M⊕ planet far away makes every planet's "
                  "perihelion drift.")

        over = [pl["name"] for pl in planets if pl["rate_averaged_mas_cy"] > pl["bound_mas_cy"]]
        if over != ["Saturn"]:
            raise ValueError(f"the caption says only Saturn's bound is broken; data says {over}")
        ks = next(k for k, pl in enumerate(planets) if pl["name"] == "Saturn")
        ps = planets[ks]
        ring_lo = np.log10(ps["rate_aphelion_mas_cy"]) - 0.25
        ring_hi = np.log10(ps["rate_perihelion_mas_cy"]) + 0.25
        ring = Polygon(ax.c2p(ks + 0.06, ring_lo), ax.c2p(ks + 0.94, ring_lo),
                       ax.c2p(ks + 0.94, ring_hi), ax.c2p(ks + 0.06, ring_hi),
                       color=P.FG, stroke_width=1.8)
        self.play(FadeIn(bounds, lag_ratio=0.15), FadeIn(key[2]), run_time=1.0)
        self.play(Create(ring), run_time=0.5)
        cap = layout.say(self, "Only Saturn, ranged by Cassini, has a limit the planet would break.",
                         cap)

        # 2. Saturn's rate against where the planet is on its orbit
        f = np.array(sat["f_deg"])
        rate = np.array(sat["rate_mas_cy"])
        bound = sat["bound_mas_cy"]
        top = float(np.ceil(rate.max()))
        ax2 = Plot((0, 360), (0, top), list(range(0, 361, 60)), list(range(0, int(top) + 1)),
                   "where the planet is on its orbit  (0° = perihelion)",
                   "Saturn's drift  (mas per century)", width=10.0, height=4.1,
                   centre=(0.35, 0.6), x_fmt="{:g}°")
        excluded = VGroup(ax2.band(0, f_lo, 0, top, P.RED, opacity=0.16),
                          ax2.band(f_hi, 360, 0, top, P.RED, opacity=0.16))
        allowed = ax2.band(f_lo, f_hi, 0, top, P.TEAL, opacity=0.13)
        curve = ax2.curve(f, rate, P.ORANGE, stroke_width=3.5)
        bline = ax2.hline(bound, P.RED, stroke_width=2.5)
        blab = layout.label(f"Saturn's limit  {bound:.2f}", font_size=16, color=P.RED)
        blab.next_to(ax2.p(180, bound), UP, buff=0.12)

        self.play(FadeOut(VGroup(ax, furniture, names, bars, bounds, key, ring)),
                  FadeIn(ax2), run_time=0.8)
        self.play(Create(curve), run_time=1.4)
        cap = layout.say(self, "The pull falls as distance cubed, so it depends on where "
                               "the planet is.", cap)

        y_top, y_mid = 0.62 * top, 0.4 * top
        span = Line(ax2.p(f_lo, y_top), ax2.p(f_hi, y_top), color=P.TEAL, stroke_width=3)
        span_l = layout.label(f"reproduced: allowed from {f_lo:.0f}° to {f_hi:.0f}°", font_size=16,
                              color=P.TEAL).next_to(span, UP, buff=0.12)
        pspan = Line(ax2.p(pub["allowed_from_deg"], y_mid), ax2.p(pub["allowed_to_deg"], y_mid),
                     color=P.FG, stroke_width=3)
        pspan_l = layout.label(
            f"paper: {pub['allowed_from_deg']:.0f}° to {pub['allowed_to_deg']:.0f}°",
            font_size=16).next_to(pspan, UP, buff=0.12)
        self.play(Create(bline), FadeIn(blab), run_time=0.7)
        self.play(FadeIn(excluded), FadeIn(allowed), run_time=0.7)
        self.play(Create(span), FadeIn(span_l), Create(pspan), FadeIn(pspan_l), run_time=0.8)
        cap = layout.say(self, "Near perihelion Saturn would drift too fast. Only the far side "
                               "passes.", cap)

        # 3. the same verdict on the orbit, with the planet flying round it
        scale = 5.6 / (2.0 * orbit["a_au"])
        a, e = orbit["a_au"] * scale, orbit["e"]
        shift = np.array([2.4, 0.15, 0.0])
        red = orbit_arc(a, e, -(360 - f_hi), f_lo, P.RED)
        teal = orbit_arc(a, e, f_lo, f_hi, P.TEAL)
        sun = orbits.sun(radius=0.11)
        VGroup(red, teal, sun).shift(shift)
        ticks = VGroup()
        for fp in (pub["allowed_from_deg"], pub["allowed_to_deg"]):
            pt = orbits.orbit_point(a, e, np.radians(fp)) + shift
            out = pt - sun.get_center()
            out = out / np.linalg.norm(out)
            ticks.add(Line(pt - 0.16 * out, pt + 0.16 * out, color=P.FG, stroke_width=3))
        peri = layout.label(f"perihelion\n{orbit['perihelion_au']:.0f} AU", font_size=16,
                            color=P.RED, line_spacing=0.9)
        peri.next_to(orbits.orbit_point(a, e, 0.0) + shift, RIGHT, buff=0.3)
        aph = layout.label(f"aphelion\n{orbit['aphelion_au']:.0f} AU", font_size=16, color=P.TEAL,
                           line_spacing=0.9)
        aph.next_to(orbits.orbit_point(a, e, np.pi) + shift, LEFT, buff=0.35)
        sun_l = layout.label("Sun and Saturn", font_size=16)
        sun_l.next_to(sun, DOWN, buff=0.14)
        notes = VGroup(
            layout.label("ruled out by Saturn's perihelion", font_size=17, color=P.RED),
            layout.label(f"allowed: beyond {d['critical_distance_au']:.0f} AU", font_size=17,
                         color=P.TEAL),
            layout.label(f"white ticks: the paper's {pub['allowed_from_deg']:.0f}° and "
                         f"{pub['allowed_to_deg']:.0f}°", font_size=17),
        ).arrange(DOWN, buff=0.16, aligned_edge=LEFT)
        notes.move_to([0, 2.35, 0]).to_edge(LEFT, buff=0.6)
        self.play(FadeOut(VGroup(ax2, excluded, allowed, curve, bline, blab, span,
                                 span_l, pspan, pspan_l)),
                  FadeIn(sun), FadeIn(sun_l), run_time=0.7)
        self.play(Create(red), Create(teal), FadeIn(notes), run_time=1.2)
        self.play(FadeIn(peri), FadeIn(aph), FadeIn(ticks), run_time=0.5)

        # the planet keeps Kepler time from here to the end of the scene
        mean = ValueTracker(0.6 * np.pi)
        mean.add_updater(lambda m, dt: m.increment_value(2 * np.pi * dt / LAP_SECONDS))

        def true_anom_deg():
            return np.degrees(orbits.nu_from_mean_anomaly(e, mean.get_value())) % 360.0

        def rate_now():
            return float(np.interp(true_anom_deg(), f, rate))

        planet = always_redraw(lambda: Dot(
            orbits.orbit_point(a, e, np.radians(true_anom_deg())) + shift, radius=0.11,
            color=P.BLUE).set_z_index(6))
        tether = always_redraw(lambda: DashedLine(
            sun.get_center(), orbits.orbit_point(a, e, np.radians(true_anom_deg())) + shift,
            color=P.MUTED, stroke_width=1.5))

        # Building a Text is slow and the far side of the orbit repeats the same
        # few readings, so each distinct line is built once.
        built = {}

        def line(text, font_size, color, weight="NORMAL"):
            if (text, color) not in built:
                built[(text, color)] = layout.label(text, font_size=font_size, color=color,
                                                    weight=weight)
            return built[(text, color)].copy()

        def meter():
            v = rate_now()
            col = P.RED if v > bound else P.TEAL
            head = line("Saturn's drift now", 17, P.FG)
            val = line(f"{v:.2f} mas per century", 26, col, weight="BOLD")
            verdict = line("too fast: ruled out" if v > bound else "under the limit: allowed",
                           17, col)
            g = VGroup(head, val, verdict).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
            return g.move_to([0, -1.15, 0]).to_edge(LEFT, buff=0.6)

        readout = always_redraw(meter)
        bound_note = layout.label(f"Saturn's limit: {bound:.2f}", font_size=17, color=P.RED)
        bound_note.move_to([0, -2.15, 0]).to_edge(LEFT, buff=0.6)
        # redrawn mobjects change shape every frame, so they are added, not faded in
        self.add(mean, planet, tether, readout)
        self.play(FadeIn(bound_note), run_time=0.6)
        cap = layout.say(self, "The planet lingers far out, where Saturn cannot feel it.", cap,
                         settle=2.0)
        share = d["allowed_time_fraction"]
        cap = layout.say(self, f"It spends {100 * share:.0f}% of every orbit on the allowed arc.",
                         cap, settle=1.5)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Saturn says the planet is on the far half of its orbit, not near perihelion.",
            settle=1.5)
