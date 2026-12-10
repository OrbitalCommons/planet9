"""Meisner et al. (2017) -- a 3pi search for Planet Nine at 3.4 microns with
WISE and NEOWISE.

The 2016 coadd search covered one patch; this one covers every part of the sky
away from the crowded galactic plane and finds nothing brighter than W1 = 16.7.
What that excludes depends on how Planet Nine shines at 3.4 µm: its own heat
fades as the square of distance, reflected sunlight as the fourth power.
Reproduced in p9-2018-wise-search: the footprint mask, the brightness curves
and the scored population of predicted planets are the crate's own
(anim.json -> papers -> p9-2018-wise-search).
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
    LaggedStart,
    Polygon,
    Scene,
    SurroundingRectangle,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper, sky

CRATE = "p9-2018-wise-search"


class WiseSearch2018(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pop = d["population"]
        mask = d["mask"]
        depth = d["published_depth_w1"]

        self.add(paper.scene_header(CRATE))

        # 1. the footprint: everything but the galactic plane
        m = sky.SkyMap(width=10.0, dec_range=(-80, 80), centre=(-0.9, 0.55, 0.0))
        ecl, gal = m.reference_curves()
        whole = m.dec_band(-90, 90, opacity=0.16)
        plane = m.cells(mask["ra_centres"], mask["dec_centres"], mask["masked"], color=P.RED,
                        vmax=1.0, max_opacity=0.35, floor=0.5)
        dots = m.dots(pop, color=P.TEAL, radius=0.028)
        self.play(FadeIn(m), Create(ecl), Create(gal), run_time=1.0)
        self.play(FadeIn(dots, lag_ratio=0.02), run_time=1.4)
        cap = layout.say(self, f"{len(pop)} Planet Nines drawn from the predicted orbits")

        tally = _readout("sky searched", f"{100 * d['sky_fraction']:.0f}%",
                         f"paper: {100 * d['published_sky_fraction']:.0f}%", P.PURPLE)
        tally.next_to(m.frame, RIGHT, buff=0.4).align_to(m.frame, UP)
        self.play(FadeIn(whole), run_time=0.7)
        self.play(FadeIn(plane, lag_ratio=0.01), run_time=1.2)
        self.play(FadeIn(tally), run_time=0.4)
        cap = layout.say(
            self, "WISE searched all but the crowded galactic plane and found nothing", cap)
        self.play(FadeOut(VGroup(m, ecl, gal, whole, plane, dots, tally, cap)), run_time=0.4)

        # 2. but how bright is Planet Nine in this band?  Slide it outward.
        c = d["curve"]
        dist = np.array(c["distance_au"])
        refl = np.array(c["w1_reflected_10me"])
        lum = np.array(c["w1_luminous"])
        plot = Plot([100, 1100], [23.0, 12.0], [200, 400, 600, 800, 1000],
                    [22, 20, 18, 16, 14, 12], "distance from the Sun (AU)",
                    "W1 magnitude (brighter upward)", centre=(0.35, 0.45), height=4.4)
        sun_c = plot.curve(dist, refl, P.SUN)
        lum_c = plot.curve(dist, lum, P.BLUE)
        limit = plot.hline(depth, P.PURPLE)
        limit_lab = layout.label(f"WISE limit W1 = {depth:.1f}", font_size=17, color=P.PURPLE)
        limit_lab.next_to(plot.p(470, depth), UP, buff=0.1)
        lum_lab = layout.label("its own heat", font_size=18, color=P.BLUE)
        lum_lab.move_to(plot.p(300, 13.0))
        sun_lab = layout.label("reflected sunlight", font_size=18, color=P.SUN)
        sun_lab.next_to(plot.p(150, 22.2), RIGHT, buff=0.1)
        self.play(FadeIn(plot), FadeIn(limit), FadeIn(limit_lab), Create(lum_c), Create(sun_c),
                  FadeIn(lum_lab), FadeIn(sun_lab), run_time=1.6)
        cap = layout.say(
            self, "Its own heat fades slowly with distance; reflected sunlight fades fast")

        t = ValueTracker(float(dist[0]) + 20.0)

        def rider(curve, colour):
            def build():
                x = t.get_value()
                y = float(np.interp(x, dist, curve))
                col = colour if y <= depth else P.RED
                return Dot(plot.p(x, y), radius=0.09, color=col)
            return always_redraw(build)

        cursor = always_redraw(lambda: plot.vline(t.get_value(), P.SUBTLE, stroke_width=1.2))
        readout = always_redraw(lambda: layout.label(
            f"planet at {t.get_value():.0f} AU", font_size=18, color=P.FG).next_to(
                plot.p(float(dist[-1]), 12.0), UP, buff=0.12).align_to(
                    plot.p(float(dist[-1]), 12.0), RIGHT))
        r_sun, r_lum = rider(refl, P.SUN), rider(lum, P.BLUE)
        self.play(FadeIn(cursor), FadeIn(r_sun), FadeIn(r_lum), FadeIn(readout), run_time=0.4)
        cap = layout.say(self, "Move it outward: below the dashed line WISE cannot see it",
                         cap, hold=False)
        self.play(t.animate.set_value(float(dist[-1]) - 50.0), run_time=4.0,
                  rate_func=lambda a: a)
        self.play(FadeOut(VGroup(cursor, r_sun, r_lum, readout)), run_time=0.3)

        reach = VGroup()
        for x, side in ((d["reach_reflected_10me_au"], UP + RIGHT), (d["reach_luminous_au"], DOWN)):
            dot = Dot(plot.p(x, depth), radius=0.08, color=P.GREEN)
            lab = layout.label(f"{x:.0f} AU", font_size=17, color=P.GREEN)
            lab.next_to(dot, side, buff=0.12)
            reach.add(dot, lab)
        lo, hi = d["published_reach_au"]
        self.play(FadeIn(reach, lag_ratio=0.3), run_time=0.7)
        cap = layout.say(
            self, f"Reach: {d['reach_reflected_10me_au']:.0f} AU in sunlight, "
            f"{d['reach_luminous_au']:.0f} AU by its own heat (paper: {lo:.0f}-{hi:.0f})", cap)
        self.play(FadeOut(VGroup(plot, sun_c, lum_c, limit, limit_lab, lum_lab, sun_lab, reach,
                                 cap)), run_time=0.4)

        # 3. what that excludes among the predicted planets
        r_lum_au, r_sun_au = d["reach_luminous_au"], d["reach_reflected_10me_au"]
        dd = np.array([s["dist_au"] for s in pop])
        hit = np.array([bool(s["in_luminous_reach"]) for s in pop])
        edges = np.arange(150.0, 1000.01, 50.0)
        n_hit, _ = np.histogram(dd[hit], bins=edges)
        n_all, _ = np.histogram(dd, bins=edges)
        top = int(np.ceil(n_all.max() / 20.0) * 20)
        hplot = Plot([150, 1000], [0, top], [200, 400, 600, 800, 1000],
                     list(range(0, top + 1, top // 4)), "distance of the predicted planet today (AU)",
                     "predicted planets", centre=(-0.6, 0.4), width=9.0, height=4.0)
        bars_hit = _bars(hplot, edges, n_hit, np.zeros_like(n_hit), P.TEAL)
        bars_rest = _bars(hplot, edges, n_all - n_hit, n_hit, P.TEAL)
        self.play(FadeIn(hplot), FadeIn(VGroup(*bars_hit, *bars_rest), lag_ratio=0.05),
                  run_time=1.2)

        m_sun = plot_marker(hplot, r_sun_au, top, f"sunlight reach {r_sun_au:.0f} AU", P.SUN,
                            LEFT)
        m_lum = plot_marker(hplot, r_lum_au, top, f"own-heat reach {r_lum_au:.0f} AU", P.BLUE,
                            RIGHT)
        f_lum, f_sun = d["fraction_luminous"], d["fraction_reflected"]
        box_lum = _readout("if it glows", f"{100 * f_lum:.0f}%", None, P.RED)
        box_sun = _readout("if only sunlit", f"{100 * f_sun:.1f}%", None, P.SUN)
        head = layout.label("ruled out", font_size=18, color=P.FG)
        boxes = VGroup(head, box_lum, box_sun).arrange(DOWN, buff=0.22)
        boxes.to_edge(RIGHT, buff=0.5).align_to(hplot.p(0, 0.95 * top), UP)
        self.play(Create(m_sun), Create(m_lum), run_time=0.8)
        cap = layout.say(self, "In the footprint and within reach, a planet is ruled out",
                         hold=False)
        self.play(LaggedStart(*[b.animate.set_fill(P.RED, opacity=0.8) for b in bars_hit],
                              lag_ratio=0.15), run_time=2.2)
        self.play(FadeIn(boxes, lag_ratio=0.3), run_time=1.0)
        self.wait(1.0)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"WISE rules out {100 * f_lum:.0f}% of the predicted orbits, "
            "but only if Planet Nine glows.", settle=1.0)


def _readout(title, value, note, colour):
    """A boxed number with a readable title (and an optional comparison)."""
    rows = [layout.label(title, font_size=17, color=P.FG),
            layout.label(value, font_size=28, color=colour, weight="BOLD")]
    if note:
        rows.append(layout.label(note, font_size=16, color=P.SUBTLE))
    g = VGroup(*rows).arrange(DOWN, buff=0.1)
    box = SurroundingRectangle(g, color=colour, buff=0.18, corner_radius=0.08)
    box.set_fill(colour, opacity=0.06)
    return VGroup(box, g)


def _bars(plot, edges, counts, base, colour):
    bars = []
    for k, n in enumerate(counts):
        if n <= 0:
            continue
        a = plot.p(edges[k], base[k])
        b = plot.p(edges[k + 1], base[k] + n)
        bar = Polygon(a, [b[0], a[1], 0], b, [a[0], b[1], 0], color=colour, stroke_width=0.6)
        bars.append(bar.set_fill(colour, opacity=0.55))
    return bars


def plot_marker(plot, x, top, text, colour, edge):
    """A dashed marker at ``x`` whose label sits above it, flush to one side."""
    line = plot.vline(x, colour, y_from=0, y_to=top)
    lab = layout.label(text, font_size=17, color=colour)
    lab.next_to(line.get_end(), UP, buff=0.1).align_to(line.get_end(), edge)
    return VGroup(line, lab)
