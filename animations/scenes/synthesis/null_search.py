"""The Rubin footprint stays visible through filtering and recovery tests.

A counting funnel ends at zero candidates. Injection dots turn green or red
in three located tiles, then the known object JW80 is marked at its recorded position.
"""
import numpy as np
from manim import (
    LEFT, RIGHT, UP, Circle, Create, Dot, FadeIn, FadeOut, LaggedStart, Line, Rectangle,
    Scene, Star, ValueTracker, VGroup, always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, sky

FUNNEL_X = [-4.8, -1.6, 1.6, 4.8]
PANEL_X = [-4.35, -0.55, 3.2]
PANEL_Y = -1.95
PANEL_W, PANEL_H = 3.6, 0.9


def count_label(tracker, x, color):
    return always_redraw(lambda: layout.label(f"{int(round(tracker.get_value())):,}",
                                              font_size=30, color=color).move_to([x, -2.05, 0]))


class SynthesisNullSearch(Scene):
    def construct(self):
        d = dataio.section("synthesis")["null_search"]
        archived = d["archived"]
        run_label = "Recomputed run" if archived["rerun"] else "Archived run"
        self.add(layout.scene_title("SYNTHESIS", "A null search, with a measured recovery rate"))
        m = sky.SkyMap(width=12.2, dec_range=(-65, 45), centre=(0, 0.9, 0))
        strips = VGroup()
        for ra_start in range(0, 360, 15):
            samples = [point for point in d["sky"]
                       if ra_start <= point["ra_deg"] < ra_start + 15]
            if samples:
                strips.add(m.dots(samples, color=P.PURPLE, radius=0.025))
        footprint_name = layout.label("Observed Rubin footprint", font_size=23, color=P.PURPLE)
        footprint_name.move_to([-3.2, 2.45, 0])
        cap = layout.say(
            self, f"{d['visits']:,} Rubin visits, {d['first_night']} to {d['last_night']}",
            hold=False,
        )
        self.play(Create(m), run_time=0.7)
        self.play(
            LaggedStart(*[FadeIn(strip) for strip in strips], lag_ratio=0.12),
            FadeIn(footprint_name), run_time=4,
        )

        funnel = VGroup()
        counters = []
        funnel_data = [
            ("alerts", d["alerts"]),
            ("detections kept", archived["detections"]),
            ("linked tracklets", archived["linked_tracklets"]),
            ("candidates", archived["candidates"]),
        ]
        previous_value = d["alerts"]
        provenance = layout.label(f"{run_label}: search and injection results", font_size=18,
                                  color=P.SUBTLE).move_to([5.7, 2.45, 0], aligned_edge=RIGHT)
        for index, ((name, value), x) in enumerate(zip(funnel_data, FUNNEL_X)):
            stage = VGroup(layout.label(name, font_size=19).move_to([x, -1.6, 0]))
            if value is None:
                stage.add(layout.label("not reported", font_size=19, color=P.SUBTLE)
                          .move_to([x, -2.05, 0]))
            else:
                tracker = ValueTracker(0 if index == 0 or value == 0 else previous_value)
                stage.add(count_label(tracker, x, P.RED if value == 0 else P.GREEN))
                if value > 0:
                    stage.add(Rectangle(
                        width=2.5 * value / d["alerts"], height=0.08, stroke_width=0,
                        fill_color=P.GREEN, fill_opacity=0.8,
                    ).move_to([x, -2.4, 0]))
                counters.append((tracker, value))
                previous_value = value
            funnel.add(stage)
        connectors = VGroup(*[
            Line([x + 1.37, -2.05, 0], [x + 1.78, -2.05, 0], color=P.MUTED)
            for x in FUNNEL_X[:3]
        ])
        cap = layout.say(self, "Filtering these detections left no candidates", cap, hold=False)
        self.play(FadeIn(funnel[0]), FadeIn(provenance), run_time=0.5)
        self.play(counters[0][0].animate.set_value(counters[0][1]), run_time=1.3)
        self.play(FadeIn(funnel[1]), Create(connectors[0]), run_time=0.4)
        self.play(counters[1][0].animate.set_value(counters[1][1]), run_time=1.3)
        self.play(FadeIn(funnel[2]), Create(connectors[1]), run_time=0.5)
        self.play(FadeIn(funnel[3]), Create(connectors[2]), run_time=0.5)
        self.wait(0.8)

        panels = VGroup()
        leaders = VGroup()
        recovery_animations = []
        for x, tile in zip(PANEL_X, archived["efficiencies"]):
            frame = Rectangle(width=PANEL_W, height=PANEL_H, color=P.MUTED, stroke_width=1)
            frame.move_to([x, PANEL_Y, 0])
            dots = VGroup()
            for k in range(tile["injected"]):
                dot = Dot([0.15 * (k % 8), -0.15 * (k // 8), 0], radius=0.05, color=P.MUTED)
                dots.add(dot)
            dots.move_to([x - PANEL_W / 2 + 0.2, PANEL_Y, 0], aligned_edge=LEFT)
            for k, dot in enumerate(dots):
                result_color = P.GREEN if k < tile["recovered"] else P.RED
                recovery_animations.append(dot.animate.set_color(result_color))
            text = VGroup(
                layout.label(f"Tile {tile['tile']}", font_size=19, color=P.ORANGE),
                layout.label(f"{tile['recovered']} of {tile['injected']} found", font_size=19,
                             color=P.FG),
            ).arrange(direction=np.array([0, -1, 0]), buff=0.12, aligned_edge=LEFT)
            text.next_to(dots, RIGHT, buff=0.3)
            point = m.p(tile["ra_deg"], tile["dec_deg"])
            marker = Circle(radius=0.09, color=P.ORANGE, stroke_width=2.5).move_to(point)
            start_x = min(max(point[0], x - PANEL_W / 2 + 0.15), x + PANEL_W / 2 - 0.15)
            start = np.array([start_x, PANEL_Y + PANEL_H / 2, 0])
            direction = (point - start) / np.linalg.norm(point - start)
            leaders.add(Line(start, point - 0.09 * direction, color=P.ORANGE, stroke_width=1.5),
                        marker)
            panels.add(VGroup(frame, dots, text))
        cap = layout.say(self, "Injected fake planets test recovery: green found, red missed",
                         cap, hold=False)
        self.play(FadeOut(funnel), FadeOut(connectors), FadeOut(footprint_name), run_time=0.5)
        self.play(FadeIn(panels), Create(leaders), run_time=1.0)
        self.play(LaggedStart(*recovery_animations, lag_ratio=0.02), run_time=4)
        self.wait(1.0)

        known_position = m.p(archived["known_ra_deg"], archived["known_dec_deg"])
        known = Star(n=5, outer_radius=0.14, color=P.GREEN, fill_opacity=1)
        known.move_to(known_position)
        known_name = layout.label(archived["known_object"], font_size=24, color=P.GREEN)
        known_name.move_to(known_position + np.array([-1.45, -0.75, 0]))
        pointer = Line(known_name.get_corner(UP + RIGHT) + [0.02, 0.02, 0],
                       known_position + [-0.1, -0.08, 0], color=P.GREEN, stroke_width=1.5)
        cap = layout.say(self, "Separately, alerts with known object names include this match to our census", cap,
                         hold=False)
        self.play(FadeOut(panels), FadeOut(leaders), run_time=0.5)
        self.play(FadeIn(funnel), FadeIn(connectors), run_time=0.6)
        self.play(FadeIn(known, scale=2.5), FadeIn(known_name), Create(pointer), run_time=1.0)
        self.play(known.animate.scale(1.4), rate_func=lambda t: np.sin(np.pi * t), run_time=0.8)
        self.wait(0.8)
        self.play(FadeOut(cap), run_time=0.4)
        rates = [tile["efficiency"] for tile in archived["efficiencies"]]
        layout.show_takeaway(
            self, f"Zero candidates, and {100 * min(rates):.0f}-{100 * max(rates):.0f}% of "
                  "injected planets were recovered per tile.", settle=1.0)
