"""Naess et al. (2021) -- the Atacama Cosmology Telescope: a search for Planet 9.

At millimetre wavelengths Planet Nine's own heat is in the Rayleigh-Jeans
regime, so its flux falls only as the inverse square of distance. ACT's maps
are sensitive to 4-12 mJy at 150 GHz depending on position; wherever the
planet's predicted flux beats that limit, the null search rules it out.
Reproduced in p9-2021-act-mm: the flux curves, the limits and the reach in
mass and distance are the crate's own (anim.json -> papers -> p9-2021-act-mm).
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
    Polygon,
    Scene,
    SurroundingRectangle,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper

CRATE = "p9-2021-act-mm"


def _readout(title, value, note, colour):
    """A boxed number with a readable title and comparison."""
    rows = [layout.label(title, font_size=17, color=P.FG),
            layout.label(value, font_size=28, color=colour, weight="BOLD"),
            layout.label(note, font_size=16, color=P.SUBTLE)]
    g = VGroup(*rows).arrange(DOWN, buff=0.1)
    box = SurroundingRectangle(g, color=colour, buff=0.18, corner_radius=0.08)
    box.set_fill(colour, opacity=0.06)
    return VGroup(box, g)


def _crossing(dist, flux, limit):
    """Distance where a falling flux curve drops to ``limit`` (interpolated)."""
    return float(np.interp(-limit, -np.asarray(flux), np.asarray(dist)))


class ActMm2021(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        dist = np.array(d["distance_au"])
        c5, c10 = d["cases"]
        lo, hi = d["limit_lo_mjy"], d["limit_hi_mjy"]
        self.add(paper.scene_header(CRATE))

        # 1. the planet's millimetre glow against ACT's noise floor
        plot = Plot([200, 1100], [0.5, 60.0], [200, 400, 600, 800, 1000], [1, 3, 10, 30],
                    "distance from the Sun (AU)", "150 GHz flux density (mJy)", y_log=True,
                    centre=(0.35, 0.5), height=4.3)
        f10 = plot.curve(dist, c10["flux_150_mjy"], P.BLUE)
        f5 = plot.curve(dist, c5["flux_150_mjy"], P.BLUE, stroke_width=2.2)
        l10 = layout.label(f"{c10['mass_earth']:.0f} Earth masses", font_size=17, color=P.BLUE)
        l10.next_to(plot.p(960, np.interp(960, dist, c10["flux_150_mjy"])), UP, buff=0.22)
        l5 = layout.label(f"{c5['mass_earth']:.0f} Earth masses", font_size=17, color=P.BLUE)
        l5.next_to(plot.p(960, np.interp(960, dist, c5["flux_150_mjy"])), DOWN, buff=0.22)
        self.play(FadeIn(plot), Create(f10), Create(f5), FadeIn(l10), FadeIn(l5), run_time=1.6)
        cap = layout.say(
            self, f"Its own heat at {c5['temp_k']:.0f} K fades only as distance squared")

        band = plot.band(200, 1100, lo, hi, P.PURPLE, opacity=0.14)
        band_lab = layout.label(f"ACT limit: {lo:.0f}-{hi:.0f} mJy across the map",
                                font_size=17, color=P.PURPLE)
        band_lab.next_to(plot.p(1100, hi), UP + LEFT, buff=0.08)
        self.play(FadeIn(band), FadeIn(band_lab), run_time=0.7)

        # sweep the limit across the map's range of depths: the excluded
        # distance (red) moves with it along each computed curve
        t = ValueTracker(lo)
        limit = always_redraw(lambda: plot.hline(t.get_value(), P.PURPLE, stroke_width=2.4))

        def hits():
            g = VGroup()
            for c in (c5, c10):
                x = _crossing(dist, c["flux_150_mjy"], t.get_value())
                g.add(Dot(plot.p(x, t.get_value()), radius=0.08, color=P.RED))
                g.add(Line(plot.p(200, t.get_value()), plot.p(x, t.get_value()), color=P.RED,
                           stroke_width=6).set_opacity(0.55))
            return g

        reach = always_redraw(hits)
        tag = always_redraw(lambda: layout.label(
            f"limit {t.get_value():.0f} mJy: {c5['mass_earth']:.0f} Earth masses ruled out to "
            f"{_crossing(dist, c5['flux_150_mjy'], t.get_value()):.0f} AU",
            font_size=18, color=P.RED).move_to(plot.p(650, 42.0)))
        self.play(FadeIn(limit), FadeIn(reach), FadeIn(tag), run_time=0.5)
        cap = layout.say(self, "Deep patches rule it out far away; shallow ones only nearby",
                         cap, hold=False)
        self.play(t.animate.set_value(hi), run_time=2.6)
        self.play(t.animate.set_value(lo), run_time=2.0)
        self.play(FadeOut(VGroup(plot, f10, f5, l10, l5, band, band_lab, limit, reach, tag,
                                 cap)), run_time=0.4)

        # 2. what that rules out, in mass and distance
        rv = d["reach_vs_mass"]
        m = np.array(rv["mass_earth"])
        deep, shallow = np.array(rv["deep_au"]), np.array(rv["shallow_au"])
        plot2 = Plot([3, 15], [100, 900], [3, 5, 7, 9, 11, 13, 15],
                     [100, 300, 500, 700, 900], "Planet Nine mass (Earth masses)",
                     "distance from the Sun (AU)", centre=(-0.9, 0.5), width=8.6, height=4.3)
        sure = Polygon(*([plot2.p(x, 100) for x in (m[0], m[-1])]
                         + [plot2.p(x, y) for x, y in zip(m[::-1], shallow[::-1])]),
                       stroke_width=0).set_fill(P.RED, opacity=0.5)
        maybe = Polygon(*([plot2.p(x, y) for x, y in zip(m, shallow)]
                          + [plot2.p(x, y) for x, y in zip(m[::-1], deep[::-1])]),
                        stroke_width=0).set_fill(P.RED, opacity=0.22)
        sure_lab = layout.label("ruled out wherever ACT looked", font_size=17, color=P.FG)
        sure_lab.next_to(plot2.p(14.8, 235), UP + LEFT, buff=0.0)
        maybe_lab = layout.label("only in its deepest patches", font_size=17, color=P.FG)
        maybe_lab.next_to(plot2.p(14.8, 470), UP + LEFT, buff=0.0)
        self.play(FadeIn(plot2), FadeIn(sure), FadeIn(sure_lab), run_time=1.0)
        self.play(FadeIn(maybe), FadeIn(maybe_lab), run_time=0.8)
        cap = layout.say(self, "Nothing was found, so this much mass and distance is ruled out")

        pubs = VGroup()
        for c in (c5, c10):
            pb = c["published"]
            x = c["mass_earth"]
            bar = Line(plot2.p(x, pb["reach_lo_au"]), plot2.p(x, pb["reach_hi_au"]),
                       color=P.FG, stroke_width=3)
            caps = VGroup(*[Line(plot2.p(x, y) + LEFT * 0.1, plot2.p(x, y) + RIGHT * 0.1,
                                 color=P.FG, stroke_width=3)
                            for y in (pb["reach_lo_au"], pb["reach_hi_au"])])
            pubs.add(bar, caps)
        pub_lab = layout.label("paper's range", font_size=17, color=P.FG)
        pub_lab.next_to(plot2.p(c10["mass_earth"], c10["published"]["reach_hi_au"]), UP,
                        buff=0.1)
        box = _readout(f"{c5['mass_earth']:.0f} M⊕ ruled out to",
                       f"{c5['reach_shallow_au']:.0f}-{c5['reach_deep_au']:.0f} AU",
                       f"paper: {c5['published']['reach_lo_au']:.0f}-"
                       f"{c5['published']['reach_hi_au']:.0f} AU", P.RED)
        box.to_edge(RIGHT, buff=0.5).align_to(plot2.p(0, 850), UP)
        self.play(Create(pubs, lag_ratio=0.2), FadeIn(pub_lab), run_time=0.9)
        self.play(FadeIn(box), run_time=0.5)
        cap = layout.say(
            self, f"Our {c5['temp_k']:.0f} K planet gives {c5['flux_150_mjy_at_500au']:.1f} mJy "
            f"at {d['table_distance_au']:.0f} AU; the paper's warmer one "
            f"{c5['published']['flux_150_mjy_at_500au']:.1f}", cap)

        wise = Dot(plot2.p(c5["mass_earth"], c5["wise_w1_reach_au"]), radius=0.09,
                   color=P.PURPLE).set_stroke(P.FG, width=1.5)
        wise_lab = layout.label(f"WISE, sunlight only: {c5['wise_w1_reach_au']:.0f} AU",
                                font_size=17, color=P.FG)
        wise_lab.next_to(wise, RIGHT, buff=0.12)
        area = _readout("searched", f"{d['area_deg2']:,.0f} deg²",
                        f"{100 * d['sky_fraction']:.0f}% of the sky", P.PURPLE)
        area.next_to(box, DOWN, buff=0.3)
        self.play(FadeIn(wise, scale=2.0), FadeIn(wise_lab), run_time=0.7)
        self.play(FadeIn(area), run_time=0.5)
        cap = layout.say(
            self, f"WISE, in reflected sunlight, reached only "
            f"{c5['wise_w1_reach_au']:.0f} AU for the same planet", cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"No glow above {lo:.0f}-{hi:.0f} mJy: a nearby, massive Planet Nine "
            "is ruled out.", settle=1.0)
