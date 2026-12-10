"""Linder & Mordasini (2016) -- evolution and magnitudes of candidate Planet Nine.

Cooling models of a small ice giant give its present temperature and radius,
and from those its brightness in every band: faint in reflected sunlight, which
falls as the fourth power of distance, but bright near 20 µm from its own heat.
Reproduced in p9-2016-linder-evolution with the workspace reflected-light
photometry and a single-temperature thermal model; the curves are the crate's
own and the open markers are the paper's tabulated magnitudes
(anim.json -> papers -> p9-2016-linder-evolution).
"""
import numpy as np
from manim import (
    RIGHT,
    UP,
    Circle,
    Create,
    FadeIn,
    FadeOut,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper

CRATE = "p9-2016-linder-evolution"


def spread_vertically(labels, gap):
    """Push labels apart so neighbours are at least ``gap`` from centre to centre."""
    ordered = sorted(labels, key=lambda m: m.get_center()[1])
    for below, above in zip(ordered, ordered[1:]):
        short = gap - (above.get_center()[1] - below.get_center()[1])
        if short > 0:
            above.shift(UP * short)


def published_marker(point):
    return Circle(radius=0.08, color=P.FG, stroke_width=2.2).move_to(point)


class LinderEvolution2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        dist = np.array(d["distance_au"])
        curves = d["curves"]
        aph = d["aphelion"]

        self.add(paper.scene_header(CRATE))

        def panel(band, y_range, y_ticks, y_label, colour):
            plot = Plot([200, 1200], y_range, [200, 400, 600, 800, 1000, 1200], y_ticks,
                        "distance from the Sun (AU)", y_label)
            lines, names = VGroup(), VGroup()
            for c in curves:
                lines.add(plot.curve(dist, c[band], colour, stroke_width=2.6))
                name = layout.label(f"{c['mass_earth']:.0f} M⊕", font_size=16, color=colour)
                name.next_to(plot.p(dist[-1], c[band][-1]), RIGHT, buff=0.1)
                names.add(name)
            spread_vertically(names, 0.3)
            orbit = VGroup()
            for au, text in ((d["perihelion_au"], "perihelion"), (d["nominal_au"], "mean"),
                             (d["aphelion_au"], "aphelion")):
                line = plot.vline(au, P.SUBTLE, stroke_width=1.2)
                lab = layout.label(f"{text} {au:.0f} AU", font_size=16, color=P.SUBTLE)
                lab.next_to(line.get_end(), UP, buff=0.08)
                orbit.add(VGroup(line, lab))
            return plot, lines, names, orbit

        def published(plot, band, key_at):
            """Open markers at the paper's tabulated magnitudes, lightest model first."""
            marks = VGroup(published_marker(
                plot.p(d["nominal_au"], d[f"{band[0]}_10me_700au_published"])))
            for row in aph:
                marks.add(published_marker(plot.p(d["aphelion_au"], row[f"{band[0]}_published"])))
            key = VGroup(published_marker([0, 0, 0]),
                         layout.label("paper's cooling models", font_size=17, color=P.FG))
            key.arrange(RIGHT, buff=0.12).move_to(plot.p(*key_at))
            return marks, key

        # 1. reflected sunlight
        plot, lines, names, orbit = panel("v_mag", [25.5, 16.5], [24, 22, 20, 18],
                                          "V magnitude (brighter upward)", P.SUN)
        self.play(FadeIn(plot), FadeIn(orbit), run_time=0.6)
        self.play(Create(lines, lag_ratio=0.15), FadeIn(names), run_time=1.6)
        cap = layout.say(self, "In reflected sunlight it fades as distance to the fourth power.")

        marks, key = published(plot, "v_mag", (450, 24.6))
        worst = max(abs(r["v_mag"] - r["v_published"]) for r in aph)
        self.play(FadeIn(key), FadeIn(marks, lag_ratio=0.3), run_time=1.2)
        cap = layout.say(
            self, f"The paper's models land within {worst:.1f} magnitudes of these curves.", cap)
        self.play(FadeOut(VGroup(plot, lines, names, orbit, marks, key, cap)), run_time=0.4)

        # 2. its own heat, near 20 µm
        plot, lines, names, orbit = panel("q_mag", [17.0, 3.0], [16, 14, 12, 10, 8, 6, 4],
                                          "Q magnitude at 20 µm (brighter upward)", P.BLUE)
        self.play(FadeIn(plot), FadeIn(orbit), run_time=0.5)
        self.play(Create(lines, lag_ratio=0.15), FadeIn(names), run_time=1.6)
        cap = layout.say(
            self, f"In the mid-infrared it shines by its own heat, about {d['t_eff_10me_k']:.0f} K.")

        marks, key = published(plot, "q_mag", (800, 4.0))
        gaps = [r["q_mag"] - r["q_published"] for r in aph]
        self.play(FadeIn(key), FadeIn(marks, lag_ratio=0.3), run_time=1.2)
        heavy = aph[-1]
        ring = Circle(radius=0.2, color=P.GREEN, stroke_width=3).move_to(
            plot.p(d["aphelion_au"], heavy["q_published"]))
        cap = layout.say(
            self, f"Our one-temperature model is {min(gaps):.1f} to {max(gaps):.1f} "
            "magnitudes fainter than the paper's.", cap)
        self.play(Create(ring), run_time=0.6)
        cap = layout.say(
            self, f"The paper's {heavy['mass_earth']:.0f} Earth-mass planet reaches "
            f"Q = {heavy['q_published']:.1f} even at aphelion.", cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Internal heat helps; survey detectability is still untested.",
            settle=1.0)
