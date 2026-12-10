"""Fienga et al. (2016) -- where Cassini ranging lets Planet Nine be.

The planet is placed at each true anomaly of the Batygin & Brown orbit, the
ephemeris is refitted, and the Earth-Saturn range residuals measured by Cassini
either grow (the planet cannot be there) or do not. The paper does this with
the full INPOP fit; the reproduction crate uses an analytic stand-in for the
fit (the tidal range signal along Saturn's Cassini-era arc with the part an
orbit fit absorbs removed).

Everything drawn comes from anim.json -> papers -> p9-2016-cassini-ranging:
the reproduced post-fit curve, the residual floor, the reproduced favoured
position, and the paper's intervals as labelled comparisons.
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
    ReplacementTransform,
    Scene,
    ValueTracker,
    VGroup,
    VMobject,
    always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, timing
from p9_manim.plot import Plot

CRATE = "p9-2016-cassini-ranging"


def signed(nu):
    """True anomaly on the paper's (-180, 180] convention."""
    return nu - 360.0 if nu > 180.0 else nu


def signed_intervals(intervals):
    """[0, 360) intervals re-expressed on (-180, 180], merged across the seam."""
    out = sorted((signed(a + 1e-9), signed(b)) for a, b in intervals)
    merged = []
    for a, b in out:
        if merged and abs(a - merged[-1][1]) < 1e-6:
            merged[-1] = (merged[-1][0], b)
        else:
            merged.append((a, b))
    return merged


def orbit_arc(a, e, f0, f1, color, stroke_width=5.0, n=80):
    m = VMobject(color=color, stroke_width=stroke_width)
    m.set_points_as_corners([orbits.orbit_point(a, e, np.radians(f))
                             for f in np.linspace(f0, f1, n)])
    return m


class CassiniRanging2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        orbit, pub = d["orbit"], d["published"]
        floor = d["floor_m"]

        nu = np.array([signed(v) for v in d["curve"]["nu_deg"]])
        post = np.array(d["curve"]["postfit_m"])
        pre = np.array(d["curve"]["prefit_m"])
        dist = np.array(d["curve"]["r_au"])
        order = np.argsort(nu)
        nu, post, pre, dist = nu[order], post[order], pre[order], dist[order]
        nu = np.concatenate([[-180.0], nu])
        post = np.concatenate([[post[-1]], post])
        pre = np.concatenate([[pre[-1]], pre])
        dist = np.concatenate([[dist[-1]], dist])

        forbidden = signed_intervals(pub["excluded_deg"])
        fav_lo, fav_hi = pub["favored_interval_deg"]

        self.add(paper.scene_header(CRATE))

        # 1. the raw tug on Saturn's range, then what survives the orbit refit
        y_lo, y_hi = 3.0, 3000.0
        ax = Plot((-180, 180), (y_lo, y_hi), list(range(-180, 181, 60)), [10, 30, 100, 300, 1000],
                  "where Planet Nine is on its orbit  (0° = perihelion)",
                  "Earth-Saturn range signal  (m)", width=9.4, height=3.8,
                  centre=(-0.35, 0.5), y_log=True, x_fmt="{:g}°")
        raw = ax.curve(nu, pre, P.ORANGE, stroke_width=3.5)
        raw_lab = layout.label("raw tug over the Cassini years", font_size=16, color=P.ORANGE)
        raw_lab.next_to(ax.p(nu[np.argmax(pre)], pre.max()), UP, buff=0.12)
        self.play(FadeIn(ax), run_time=0.7)
        self.play(Create(raw), FadeIn(raw_lab), run_time=1.5)
        cap = layout.say(self, f"A {orbit['mass_earth']:.0f} M⊕ planet tugs the Earth-Saturn "
                               "range, most from perihelion.")

        ghost = raw.copy().set_stroke(P.MUTED, width=1.6, opacity=0.7)
        curve = ax.curve(nu, post, P.ORANGE, stroke_width=3.5)
        self.add(ghost)
        self.play(ReplacementTransform(raw, curve), FadeOut(raw_lab), run_time=1.5)
        cap = layout.say(self, "Refitting Saturn's orbit absorbs most of that tug.", cap)

        # 2. the residual floor decides what would have been noticed
        fl = ax.hline(floor, P.PURPLE, stroke_width=2.5)
        fl_lab = layout.label(f"Cassini's\nnoise floor\n{floor:.0f} m", font_size=16,
                              color=P.PURPLE, line_spacing=0.9)
        fl_lab.next_to(ax.p(180, floor), RIGHT, buff=0.2)
        seen = ax.curve(nu, np.where(post >= floor, post, np.nan), P.RED, stroke_width=4.5)
        hidden = ax.curve(nu, np.where(post < floor, post, np.nan), P.TEAL, stroke_width=4.5)
        self.play(Create(fl), FadeIn(fl_lab), run_time=0.8)
        self.play(FadeOut(curve), FadeIn(seen), FadeIn(hidden), run_time=0.8)
        cap = layout.say(self, "Above Cassini's noise floor the planet would show: ruled out.",
                         cap)

        # 3. the paper's verdict from the full ephemeris fit
        bands = VGroup(*[ax.band(a, b, y_lo, y_hi, P.RED, opacity=0.2) for a, b in forbidden])
        green = ax.band(fav_lo, fav_hi, y_lo, y_hi, P.GREEN, opacity=0.3)
        wide = max(forbidden, key=lambda iv: iv[1] - iv[0])
        forb_lab = layout.label("paper: forbidden", font_size=16, color=P.RED)
        forb_lab.next_to(ax.p(0.5 * (wide[0] + wide[1]), y_hi), UP, buff=0.12)
        fav_lab = layout.label(f"paper: best fit {pub['favored_deg']:.1f}°", font_size=16,
                               color=P.GREEN)
        fav_lab.next_to(ax.p(0.5 * (fav_lo + fav_hi), y_hi), UP, buff=0.12)
        mine = Dot(ax.p(d["favored_deg"], d["favored_postfit_m"]), radius=0.09,
                   color=P.ORANGE).set_z_index(4)
        mine_lab = layout.label(f"reproduced: {d['favored_deg']:.1f}°", font_size=16,
                                color=P.ORANGE)
        mine_lab.next_to(mine, DOWN, buff=0.14)
        self.play(FadeIn(bands), FadeIn(forb_lab), run_time=0.8)
        self.play(FadeIn(green), FadeIn(fav_lab), run_time=0.6)
        cap = layout.say(self, "The paper's full refit forbids the near side and prefers one spot.",
                         cap)
        self.play(FadeIn(mine, scale=2.0), FadeIn(mine_lab), run_time=0.6)
        miss = d["favored_deg"] - pub["favored_deg"]
        cap = layout.say(self, f"The reproduction's quietest spot is {miss:.0f}° further round.",
                         cap)

        # 4. the same verdict on the orbit
        scale = 5.6 / (2.0 * orbit["a_au"])
        a, e = orbit["a_au"] * scale, orbit["e"]
        shift = np.array([2.6, 0.2, 0.0])

        def at(f_deg):
            return orbits.orbit_point(a, e, np.radians(f_deg)) + shift

        thin = orbits.ellipse_orbit(a, e, color=P.MUTED, stroke_width=1.6, opacity=0.8)
        arcs = VGroup(*[orbit_arc(a, e, f0, f1, P.RED) for f0, f1 in forbidden])
        fav = orbit_arc(a, e, fav_lo, fav_hi, P.GREEN, stroke_width=7.0)
        sun = orbits.sun(radius=0.11)
        VGroup(thin, arcs, fav, sun).shift(shift)
        sun_l = layout.label("Sun and Saturn", font_size=16)
        sun_l.next_to(sun, DOWN, buff=0.14)
        notes = VGroup(
            layout.label("paper: forbidden", font_size=18, color=P.RED),
            layout.label(f"paper: best fit, about {pub['favored_distance_au']:.0f} AU out",
                         font_size=18, color=P.GREEN),
            layout.label(f"reproduced: {d['favored_distance_au']:.0f} AU out", font_size=18,
                         color=P.ORANGE),
        ).arrange(DOWN, buff=0.22, aligned_edge=LEFT)
        notes.move_to([0, 1.9, 0]).to_edge(LEFT, buff=0.6)
        self.play(FadeOut(VGroup(ax, ghost, seen, hidden, fl, fl_lab, bands, green, forb_lab,
                                 fav_lab, mine, mine_lab)),
                  FadeIn(sun), FadeIn(sun_l), FadeIn(thin), run_time=0.8)
        self.play(Create(arcs), FadeIn(notes[0]), run_time=0.9)
        self.play(Create(fav), FadeIn(notes[1]), run_time=0.7)

        # walk the planet from the paper's spot to the reproduced one
        where = ValueTracker(pub["favored_deg"])
        planet = always_redraw(lambda: Dot(at(where.get_value()), radius=0.11,
                                           color=P.BLUE).set_z_index(6))
        tether = always_redraw(lambda: DashedLine(sun.get_center(), at(where.get_value()),
                                                  color=P.MUTED, stroke_width=1.5))

        def meter():
            r = float(np.interp(where.get_value(), nu, dist))
            g = VGroup(layout.label("a planet here is", font_size=17),
                       layout.label(f"{r:.0f} AU from the Sun", font_size=24, color=P.BLUE,
                                    weight="BOLD")).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
            return g.move_to([0, -0.6, 0]).to_edge(LEFT, buff=0.6)

        readout = always_redraw(meter)
        here = Dot(at(d["favored_deg"]), radius=0.08, color=P.ORANGE).set_z_index(4)
        self.play(FadeIn(planet), FadeIn(tether), FadeIn(readout), run_time=0.6)
        self.play(FadeOut(cap), FadeIn(here), FadeIn(notes[2]), run_time=0.4)

        text = (f"Cassini rules out the near side. Best spot: {d['favored_distance_au']:.0f} AU "
                f"here, {pub['favored_distance_au']:.0f} AU in the paper.")
        box = layout.takeaway(text)
        self.play(FadeIn(box, shift=UP * 0.15), run_time=0.8)
        self.play(where.animate.set_value(d["favored_deg"]), run_time=timing.reading_time(text))
        self.wait(1.5)
