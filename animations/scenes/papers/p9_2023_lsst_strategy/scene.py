"""Schwamb et al. (2023) -- tuning the LSST observing strategy for solar system
science.

Rubin's scheduler can trade depth, revisits and sky coverage against each
other. In this forecast, coverage has the largest effect; depth and the
number of detections required for linking also affect recovery. The paper
(Sects. 2.3.4, 4.4.1) puts Rubin's own moving-object pipeline out of reach
beyond about 100-150 au, so "found" here means imaged on enough nights for a
dedicated slow-mover search. Reproduced in p9-2023-lsst-strategy: the
footprint, the scored population, the strategy scans and the pipeline's
distance limit are the crate's own (anim.json -> papers -> p9-2023-lsst-strategy).
"""
import numpy as np
from manim import (
    DOWN,
    RIGHT,
    UP,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    GrowFromEdge,
    Rectangle,
    Scene,
    SurroundingRectangle,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper, sky

CRATE = "p9-2023-lsst-strategy"


def _readout(title, value, note, colour):
    rows = [layout.label(title, font_size=16, color=P.FG),
            layout.label(value, font_size=28, color=colour, weight="BOLD")]
    if note:
        rows.append(layout.label(note, font_size=16, color=P.FG))
    g = VGroup(*rows).arrange(DOWN, buff=0.1)
    box = SurroundingRectangle(g, color=colour, buff=0.18, corner_radius=0.08)
    box.set_fill(colour, opacity=0.06)
    return VGroup(box, g)


class LsstStrategy2023(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        fp = d["footprint"]
        pop = d["population"]
        self.add(paper.scene_header(CRATE))

        # 1. the baseline footprint against the predicted planets
        m = sky.SkyMap(width=8.8, dec_range=(-80, 80), centre=(-1.9, 0.75, 0.0))
        ecl, gal = m.reference_curves()
        found = [s for s in pop if s["p_discover"] >= 0.5]
        missed = [s for s in pop if s["p_discover"] < 0.5]
        df = m.dots(found, color=P.TEAL, radius=0.03)
        dm = m.dots(missed, color=P.TEAL, radius=0.03)
        self.play(FadeIn(m), Create(ecl), Create(gal), run_time=1.0)
        self.play(FadeIn(VGroup(df, dm), lag_ratio=0.02), run_time=1.2)
        cap = layout.say(self, f"{len(pop)} places Planet9 could be")
        band = m.dec_band(fp["dec_lo"], fp["dec_hi"], opacity=0.2)
        foot = _readout(f"Rubin's {layout.count_word(d['survey_years'])}-year survey",
                        f"dec {fp['dec_lo']:.0f}° to +{fp['dec_hi']:.0f}°",
                        f"r = {d['single_visit_depth']:.1f} per visit, "
                        f"{d['visits_per_field']} visits", P.PURPLE)
        foot.next_to(m.frame, RIGHT, buff=0.3).align_to(m.frame, UP)
        cap = layout.say(self, "Rubin will survey the southern sky", cap, hold=False)
        self.play(GrowFromEdge(band, DOWN), FadeIn(foot), run_time=1.6)
        self.wait(1.0)
        frac = _readout("imaged enough to search", f"{100 * d['fraction']:.0f}%",
                        f"Rubin's pipeline stops at {d['ssp_limit_au']:.0f} AU", P.TEAL)
        frac.next_to(foot, DOWN, buff=0.35)
        cap = layout.say(self, "Inside the footprint, almost every planet is imaged often enough.",
                         cap, hold=False)
        self.play(dm.animate.set_color(P.ORANGE).set_opacity(0.45), FadeIn(frac), run_time=1.2)
        self.wait(1.6)
        cap = layout.say(
            self, f"Paper: Rubin's own pipeline misses anything past "
            f"{d['ssp_limit_au']:.0f} AU.", cap)
        stage1 = VGroup(m, ecl, gal, band, df, dm, foot, frac)

        # 2. turn each knob: which one moves the answer?
        knobs = [
            ("by_depth", "depth_r", "depth per visit (r)", [21, 22, 23, 24, 25],
             d["single_visit_depth"], "{:g}"),
            ("by_visits", "visits", "visits needed to link", [1, 10, 20, 30],
             d["visits_for_linking"], "{:g}"),
            ("by_dec_limit", "dec_max_deg", "northern limit (dec)", [-20, 0, 20, 40],
             fp["dec_hi"], "{:g}°"),
        ]
        plots, curves, bases = VGroup(), VGroup(), VGroup()
        for k, (key, xk, xl, ticks, base, fmt) in enumerate(knobs):
            xs = np.array(d[key][xk], dtype=float)
            ys = np.array(d[key]["fraction"])
            pl = Plot([ticks[0], ticks[-1]], [0, 0.8], ticks, [0, 0.2, 0.4, 0.6, 0.8], xl,
                      "found" if k == 0 else "", centre=(-3.9 + 4.3 * k, 0.75), width=3.2,
                      height=3.0, x_fmt=fmt, y_fmt=lambda v: f"{100 * v:.0f}%")
            plots.add(pl)
            curves.add(pl.curve(xs, ys, P.TEAL, stroke_width=3.5))
            bases.add(Dot(pl.p(base, float(np.interp(base, xs, ys))), radius=0.07,
                          color=P.FG))
        self.play(FadeOut(stage1), FadeOut(cap), FadeIn(plots), FadeIn(bases), run_time=0.9)

        caps = [
            f"Deeper or shallower images: {100 * min(d['by_depth']['fraction']):.0f}% to "
            f"{100 * max(d['by_depth']['fraction']):.0f}%",
            "Requiring more detections for linking changes little",
            f"How far north it looks: {100 * min(d['by_dec_limit']['fraction']):.0f}% to "
            f"{100 * max(d['by_dec_limit']['fraction']):.0f}%",
        ]
        prev = None
        for k, (key, xk, _, _, _, _) in enumerate(knobs):
            xs = np.array(d[key][xk], dtype=float)
            ys = np.array(d[key]["fraction"])
            t = ValueTracker(float(xs[0]))
            pl = plots[k]
            rider = always_redraw(lambda pl=pl, xs=xs, ys=ys, t=t: Dot(
                pl.p(t.get_value(), float(np.interp(t.get_value(), xs, ys))), radius=0.09,
                color=P.TEAL))
            prev = layout.say(self, caps[k], prev, hold=False)
            self.add(rider)
            self.play(Create(curves[k]), t.animate.set_value(float(xs[-1])), run_time=2.4,
                      rate_func=lambda a: a)
            self.remove(rider)
            self.wait(1.0)
        k0, k1 = knobs[2][3][0], knobs[2][3][-1]
        corner_a, corner_b = plots[2].p(k0, 0.0), plots[2].p(k1, 0.8)
        box = Rectangle(width=corner_b[0] - corner_a[0] + 0.9,
                        height=corner_b[1] - corner_a[1] + 1.25, color=P.TEAL,
                        stroke_width=2.5).move_to(
            0.5 * (corner_a + corner_b) + np.array([-0.2, -0.3, 0]))
        prev = layout.say(
            self, f"Paper: most cadence choices move its scores by under "
            f"{100 * d['published_typical_spread']:.0f}%", prev, hold=False)
        self.play(Create(box), run_time=1.2)
        self.wait(1.8)
        self.play(FadeOut(prev), run_time=0.3)

        layout.show_takeaway(
            self, "Coverage has the largest effect in this forecast.", settle=1.0)
