"""Shankman et al. (2017) -- OSSOS VI: striking biases in the detection of large
semimajor axis trans-Neptunian objects.

OSSOS recorded where it pointed and how deep it went, so its selection effects
are known. Put a population with perihelia in every direction through a survey
that looks in four patches of sky and the objects it finds look clustered. The
synthetic population, the survey blocks, the detections and the statistics are
the crate's own (anim.json -> papers -> p9-2017-ossos-bias). The four real OSSOS
objects beyond 230 AU come from the p9-2019-clustering sample.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    FadeIn,
    FadeOut,
    Line,
    Rectangle,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, sky, timing, widgets

CRATE = "p9-2017-ossos-bias"

# Real-object labels closer than this (degrees) are set on opposite sides of
# their lines instead of centred, so they cannot collide.
NEIGHBOUR_DEG = 50.0


def plated(lab):
    plate = Rectangle(width=lab.width + 0.12, height=lab.height + 0.1, stroke_width=0)
    plate.set_fill(P.BG, opacity=0.9).move_to(lab)
    return VGroup(plate, lab)


class OssosBias2017(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        lost = d["lost"]
        hist = d["varpi"]

        self.add(paper.scene_header(CRATE))

        # 1. a population with no preferred direction
        m = sky.SkyMap(width=12.0, dec_range=(-60, 60), centre=(0.0, 0.6, 0.0))
        ecl, gal = m.reference_curves()
        everyone = m.dots(d["sky_bright"], color=P.TEAL, radius=0.03, opacity=0.7)
        self.play(FadeIn(m), Create(ecl), Create(gal), run_time=1.0)
        cap = layout.say(self, "A made-up population: perihelia spread evenly around the sky",
                         hold=False)
        self.play(FadeIn(everyone, lag_ratio=0.003), run_time=1.6)
        timing.hold_to_read(self, cap, settle=0.0, extra=-0.6)

        # 2. the survey looks in four patches
        blocks = VGroup(*[
            m.polyline(b["outline"], color=P.PURPLE, stroke_width=2.4) for b in d["blocks"]])
        found = m.dots(d["sky_detected"], color=P.GREEN, radius=0.04, opacity=0.95)
        key = m.legend([("ecliptic", P.ORANGE), ("galactic plane ±10°", P.PURPLE),
                        ("survey blocks", P.PURPLE), ("found", P.GREEN)], font_size=17)
        key.next_to(m.frame, DOWN, buff=0.7)
        cap = layout.say(self, f"The survey looks in {len(d['blocks'])} blocks near the "
                               f"ecliptic, to magnitude {d['limiting_mag']:.1f}", cap,
                         hold=False)
        self.play(Create(blocks), FadeIn(key), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0.0, extra=-0.8)
        cap = layout.say(self, f"It finds {100 * lost['detected']:.0f}%; "
                               f"{100 * lost['outside_blocks']:.0f}% were at perihelion "
                               f"somewhere it never looked", cap, hold=False)
        self.play(everyone.animate.set_opacity(0.2), FadeIn(found, lag_ratio=0.01),
                  run_time=1.6)
        timing.hold_to_read(self, cap, settle=0.2)
        self.play(FadeOut(VGroup(m, ecl, gal, everyone, blocks, found, key, cap)), run_time=0.6)

        # 3. what that does to the perihelion directions
        edges = np.array(hist["edges_deg"])
        parent = 100 * np.array(hist["parent"])
        seen = 100 * np.array(hist["detected"])
        top = float(np.ceil(seen.max() / 2.0) * 2 + 2)
        ax, labels = widgets.labeled_axes(
            [0, 360, 45], [0, top, 4], x_label="longitude of perihelion (degrees)",
            y_label="share of objects (%)", y_rotate=True, numbers=True,
            x_length=10.5, y_length=3.6)
        plot = VGroup(ax, labels)
        plot.shift(UP * (1.8 - ax.c2p(0, top)[1]))
        bars_parent = widgets.histogram(ax, edges, parent, color=P.TEAL, opacity=0.35)
        bars_seen = widgets.histogram(ax, edges, seen, color=P.GREEN, opacity=0.6)
        legend = VGroup(
            layout.label(f"the whole population: alignment {d['r_bar_parent']:.2f}",
                         font_size=19, color=P.TEAL),
            layout.label(f"the {d['n_detected']:,} found: alignment {d['r_bar_detected']:.2f}",
                         font_size=19, color=P.GREEN),
            layout.label("(alignment: 0 = every direction, 1 = one direction)", font_size=17,
                         color=P.FG),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        legend.move_to([0.0, 2.55, 0])
        self.play(Create(ax), FadeIn(labels), run_time=0.8)
        cap = layout.say(self, "The whole population: every direction about equally common",
                         hold=False)
        self.play(FadeIn(bars_parent, lag_ratio=0.03), FadeIn(legend[0]), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.0, extra=-0.8)
        cap = layout.say(self, "What the survey finds comes back looking clustered", cap,
                         hold=False)
        self.play(FadeIn(bars_seen, lag_ratio=0.05), FadeIn(legend[1:]), run_time=1.4)
        timing.hold_to_read(self, cap, legend[1:], settle=0.2)

        # 4. the real survey's objects against that expectation
        line_top = 0.9 * top
        ossos = sorted(d["ossos"], key=lambda o: o["varpi_deg"])
        real = VGroup(*[
            Line(ax.c2p(o["varpi_deg"], 0), ax.c2p(o["varpi_deg"], line_top), color=P.FG,
                 stroke_width=3.5) for o in ossos])
        names = VGroup()
        for k, o in enumerate(ossos):
            lab = layout.label(o["name"], font_size=17, color=P.FG)
            tip = ax.c2p(o["varpi_deg"], line_top)
            after = k + 1 < len(ossos) and ossos[k + 1]["varpi_deg"] - o["varpi_deg"] < NEIGHBOUR_DEG
            before = k > 0 and o["varpi_deg"] - ossos[k - 1]["varpi_deg"] < NEIGHBOUR_DEG
            if after:
                lab.next_to(tip, LEFT, buff=0.08)
            elif before:
                lab.next_to(tip, RIGHT, buff=0.08)
            else:
                lab.next_to(tip, UP, buff=0.08)
            names.add(plated(lab))
        stat = VGroup(
            layout.label(f"alignment of the {d['n_ossos']} real objects: "
                         f"{d['r_bar_ossos']:.2f}", font_size=20, color=P.FG, weight="BOLD"),
            layout.label(f"a uniform sky seen through OSSOS does at least this well "
                         f"{100 * d['p_chance']:.0f}% of the time", font_size=19, color=P.FG),
        ).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
        stat.move_to([0.0, 2.6, 0])
        cap = layout.say(self, f"The {d['n_ossos']} real OSSOS orbits beyond "
                               f"{d['a_min_au']:.0f} AU", cap,
                         hold=False)
        self.play(FadeOut(legend), FadeIn(real, lag_ratio=0.2), FadeIn(names, lag_ratio=0.2),
                  run_time=1.4)
        timing.hold_to_read(self, cap, settle=0.2)
        cap = layout.say(self, "They look no more aligned than a uniform sky would", cap,
                         hold=False)
        self.play(FadeIn(stat, lag_ratio=0.3), run_time=1.0)
        timing.hold_to_read(self, cap, stat, settle=0.0, extra=-1.5)
        self.play(FadeOut(cap), run_time=0.4)

        layout.show_takeaway(
            self, "Where a survey looks shapes what it finds; OSSOS alone shows no clustering.",
            settle=1.5)
