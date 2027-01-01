"""Simons Observatory Collaboration (2025) -- science goals and forecasts for the
enhanced Large Aperture Telescope.

The Planet Nine entry of the forecast: a 5 Earth-mass planet radiating at ~40 K
is a millimetre point source whose flux falls only as 1/d^2. The crate computes
that flux (shared p9-core thermal model), turns each survey depth into a
signal-to-noise curve and a reach in distance, and sets the reach against the
Brown & Batygin (2021) reference population on the mass-distance plane.
Everything drawn is from anim.json -> papers -> p9-2025-simons-forecast.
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
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2025-simons-forecast"

SURVEYS = [("act", P.PURPLE), ("so_shallow", P.ORANGE), ("so_deep", P.TEAL)]
CENTRE = (-1.7, 0.5)


def key_row(swatch, text, colour):
    return VGroup(swatch, layout.label(text, font_size=17, color=colour)).arrange(RIGHT, buff=0.14)


def line_swatch(colour):
    return Line(LEFT * 0.2, RIGHT * 0.2, color=colour, stroke_width=4)


class SimonsForecast2025(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pub = d["published"]
        body = d["body"]
        t3 = d["table3"]

        self.add(paper.scene_header(CRATE))

        # 1. signal-to-noise of a 5 Earth-mass planet against distance
        dist = np.array(d["distance_au"])
        x_lo, x_hi = 300, 1300
        pl = Plot([x_lo, x_hi], [0, 10], [300, 500, 700, 900, 1100, 1300], [0, 2, 4, 6, 8, 10],
                  "distance from the Sun (AU)", "signal-to-noise", width=7.0, height=4.2,
                  centre=CENTRE)
        # the detection threshold is the signal-to-noise at which the crate
        # reads off each survey's reach
        thresh = d["act"]["snr_threshold"]
        limit = pl.hline(thresh, P.SUBTLE, stroke_width=2)
        limit_lab = layout.label(f"detection limit: S/N {thresh:.0f}", font_size=16, color=P.SUBTLE)
        limit_lab.next_to(pl.p(x_hi, thresh), UP, buff=0.1).align_to(pl.p(x_hi, thresh), RIGHT)

        curves, drops, key = VGroup(), VGroup(), VGroup()
        for name, col in SURVEYS:
            s = d[name]
            curves.add(pl.curve(dist, s["snr_5"], col))
            reach = s["reach_5"]
            drops.add(VGroup(
                pl.vline(reach, col, y_from=0, y_to=thresh, stroke_width=2),
                Dot(pl.p(reach, thresh), radius=0.07, color=col)))
            key.add(key_row(line_swatch(col), f"{s['label']}:  {reach:.0f} AU", col))
        key.arrange(DOWN, buff=0.2, aligned_edge=LEFT)
        head = layout.label(f"reach for a {d['reference_mass_earth']:g} M⊕ planet", font_size=17, color=P.FG, weight="BOLD")
        note = VGroup(
            layout.label(f"paper: ACT {pub['act_5_min']:.0f} to {pub['act_5_max']:.0f} AU,",
                         font_size=16, color=P.FG),
            layout.label(f"SO {pub['so_shallow_5']:.0f} to {pub['so_deep_5']:.0f} AU",
                         font_size=16, color=P.FG),
            layout.label("(SO depths set from that reach)", font_size=16, color=P.SUBTLE),
            layout.label(f"paper's printed 280 GHz noise: {t3['reach_5_goal_2sigma']:.0f} AU",
                         font_size=16, color=P.FG),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        legend = VGroup(head, key, note).arrange(DOWN, buff=0.3, aligned_edge=LEFT)
        legend.move_to([4.5, 1.0, 0])

        self.play(FadeIn(pl), run_time=0.8)
        cap = layout.say(
            self, f"A {body['temp_k']:.0f} K planet glows in millimetre light, "
            "fainter with distance", hold=False)
        self.play(Create(curves[0]), run_time=1.4)
        self.play(Create(limit), FadeIn(limit_lab), run_time=0.7)
        self.play(Create(drops[0]), FadeIn(head), FadeIn(key[0]), run_time=0.8)
        self.wait(0.8)
        cap = layout.say(self, "Simons Observatory's deep survey follows it much farther out",
                         cap, hold=False)
        for k in (1, 2):
            self.play(Create(curves[k]), run_time=1.0)
            self.play(Create(drops[k]), FadeIn(key[k]), run_time=0.6)
        self.play(FadeIn(note), run_time=0.5)
        self.wait(2.4)

        # 2. reach on the mass-distance plane, against the predicted planets
        mass = np.array(d["mass_earth"])
        m_lo, m_hi, r_lo, r_hi = 2, 15, 200, 1400
        pl2 = Plot([m_lo, m_hi], [r_lo, r_hi], [2, 4, 6, 8, 10, 12, 14],
                   [200, 400, 600, 800, 1000, 1200, 1400], "mass (M⊕)",
                   "distance from the Sun (AU)", width=7.0, height=4.2, centre=CENTRE)
        deep = np.array(d["so_deep"]["reach_au"])
        pop = [p for p in d["population"] if pl2.inside(p["mass_earth"], p["dist_au"])]
        seen = [p["dist_au"] <= np.interp(p["mass_earth"], mass, deep) for p in pop]
        dots = VGroup(*[Dot(pl2.p(p["mass_earth"], p["dist_au"]), radius=0.035,
                            color=P.BLUE).set_opacity(0.85) for p in pop])
        self.play(FadeOut(VGroup(pl, limit, limit_lab, curves, drops, legend)), FadeOut(cap),
                  FadeIn(pl2), run_time=0.9)
        self.play(FadeIn(dots, lag_ratio=0.01), run_time=1.2)
        cap = layout.say(self, f"{len(d['population'])} predicted Planet9s, "
                         "by mass and distance")

        shade = Polygon(*[pl2.p(m, r) for m, r in zip(mass, deep)],
                        pl2.p(mass[-1], r_lo), pl2.p(mass[0], r_lo), stroke_width=0)
        shade.set_fill(P.TEAL, opacity=0.10)
        box = d["reference_box"]
        frame = Polygon(pl2.p(box["mass_min"], box["dist_min"]),
                        pl2.p(box["mass_max"], box["dist_min"]),
                        pl2.p(box["mass_max"], box["dist_max"]),
                        pl2.p(box["mass_min"], box["dist_max"]),
                        color=P.FG, stroke_width=2)
        reach_curves, key2 = VGroup(), VGroup()
        for name, col in SURVEYS:
            s = d[name]
            reach_curves.add(pl2.curve(mass, s["reach_au"], col))
            key2.add(key_row(line_swatch(col),
                             f"{s['label']}:  {100 * s['box_fraction']:.0f}%", col))
        key2.arrange(DOWN, buff=0.2, aligned_edge=LEFT)
        head2 = VGroup(
            layout.label("share of the white box", font_size=17, color=P.FG, weight="BOLD"),
            layout.label("each survey reaches", font_size=17, color=P.FG, weight="BOLD"),
        ).arrange(DOWN, buff=0.08, aligned_edge=LEFT)
        m_ref = box["mass_min"]
        marks = VGroup(Dot(pl2.p(m_ref, pub["so_shallow_5"]), radius=0.08, color=P.FG),
                       Dot(pl2.p(m_ref, pub["so_deep_5"]), radius=0.08, color=P.FG))
        marks_key = key_row(Dot(radius=0.08, color=P.FG), "the paper's SO reach", P.FG)
        legend2 = VGroup(head2, key2, marks_key).arrange(DOWN, buff=0.3, aligned_edge=LEFT)
        legend2.move_to([4.5, 1.0, 0])

        cap = layout.say(self, "Each survey would detect every planet below its line", cap,
                         hold=False)
        for k in range(3):
            self.play(Create(reach_curves[k]), run_time=0.8)
        self.play(FadeIn(shade),
                  *[dot.animate.set_color(P.TEAL) for dot, hit in zip(dots, seen) if hit],
                  run_time=1.2)
        self.play(Create(frame), FadeIn(head2), FadeIn(key2, lag_ratio=0.3), run_time=1.2)
        self.play(FadeIn(marks, scale=1.5), FadeIn(marks_key), run_time=0.6)
        self.wait(2.2)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"At its printed 280 GHz depth, Simons could rule out a "
                  f"{d['reference_mass_earth']:g} M⊕ Planet9 out to "
                  f"{t3['reach_5_goal_2sigma']:.0f} AU.", settle=1.0)
