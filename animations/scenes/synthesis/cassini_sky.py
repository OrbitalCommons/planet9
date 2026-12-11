"""A full reference-orbit track becomes a highlighted Cassini phase arc.

The allowed arc lies below the Rubin boundary, while the space strategy's
planned fields and time budget concentrate mostly above it.
"""
from manim import DOWN, LEFT, Create, Dot, FadeIn, FadeOut, LaggedStart, Line, Scene, VGroup

import p9_manim as P
from p9_manim import dataio, layout, sky


class SynthesisCassiniSky(Scene):
    def construct(self):
        d = dataio.section("synthesis")["cassini_sky"]
        self.add(layout.scene_title("SYNTHESIS", "Cassini's arc and the space-search plan"))
        m = sky.SkyMap(width=12.0, dec_range=(-75, 75), centre=(0, 0.4, 0))
        boundary = d["rubin_dec_max"]
        south = m.dec_band(-75, boundary, color=P.PURPLE, opacity=0.12)
        north = m.dec_band(boundary, 75, color=P.TEAL, opacity=0.1)
        north_name = layout.label("North of Rubin's nominal boundary", font_size=23, color=P.TEAL)
        north_name.move_to([-5.6, 2.62, 0], aligned_edge=LEFT)
        south_name = layout.label("South of the boundary", font_size=23, color=P.PURPLE)
        south_name.move_to([-5.6, -1.75, 0], aligned_edge=LEFT)
        self.play(Create(m), run_time=0.8)
        cap = layout.say(self, f"Rubin's nominal northern boundary is {boundary:+.0f}°, "
                         "but coverage also has gaps", hold=False)
        self.play(FadeIn(south), FadeIn(north), FadeIn(north_name), FadeIn(south_name),
                  run_time=1.2)
        self.wait(1.2)

        reference = dataio.section("sky")
        galactic = m.polyline(reference["galactic_plane"], color=P.MUTED,
                              stroke_width=1, dashed=True, opacity=0.45)
        track = m.polyline(d["track"], color=P.BLUE, stroke_width=2.2)
        track_name = layout.label("Reference orbit", font_size=23, color=P.BLUE)
        track_name.move_to([-5.6, m.p(0, -1)[1], 0], aligned_edge=LEFT)
        cap = layout.say(self, "The blue curve is the reference orbit's path across the sky",
                         cap, hold=False)
        self.play(Create(track), Create(galactic), FadeIn(track_name), run_time=3)
        self.wait(0.5)

        arc = m.polyline(d["arc"], color=P.ORANGE, stroke_width=7)
        arc_point = m.p(*d["arc"][len(d["arc"]) // 2])
        arc_name = layout.label("Cassini-allowed arc", font_size=23, color=P.ORANGE)
        arc_name.move_to([3.4, -1.2, 0])
        arc_leader = Line(arc_name.get_top() + [0, 0.05, 0], arc_point + [0, -0.1, 0],
                          color=P.ORANGE, stroke_width=1.5)
        cap = layout.say(self, "For this reference orbit, Cassini allows this stretch, including a margin",
                         cap, hold=False)
        self.play(Create(arc), FadeIn(arc_name), Create(arc_leader), run_time=2.5)
        self.wait(0.6)
        arc_fraction = layout.label(
            f"{100 * d['arc_south_fraction']:.0f}% south of boundary", font_size=23, color=P.ORANGE,
        ).next_to(arc_name, DOWN, buff=0.14)
        cap = layout.say(self, f"It runs from {d['dec_min']:+.0f}° to {d['dec_max']:+.0f}°, "
                         "south of that boundary", cap, hold=False)
        self.play(FadeIn(arc_fraction), run_time=0.8)
        self.play(arc.animate.set_stroke(width=11), rate_func=lambda t: 4 * t * (1 - t),
                  run_time=1.0)
        self.wait(0.8)

        planned = VGroup()
        largest = max(field["hours"] for field in d["planned"])
        for field in d["planned"]:
            if m.inside(field["dec_deg"]):
                size = 0.012 + 0.038 * field["hours"] / largest
                planned.add(Dot(m.p(field["ra_deg"], field["dec_deg"]),
                                radius=size, color=P.TEAL, fill_opacity=0.6))
        plan_fraction = layout.label(
            f"{100 * d['strategy_north_fraction']:.0f}% of the planned "
            f"{d['strategy_hours']:.0f} hours goes north", font_size=23, color=P.TEAL,
        ).next_to(north_name, DOWN, buff=0.14, aligned_edge=LEFT)
        cap = layout.say(self, "The space-search plan spends most of its time in the north",
                         cap, hold=False)
        self.play(LaggedStart(*[FadeIn(dot, scale=0.3) for dot in planned], lag_ratio=0.004),
                  run_time=3)
        self.play(FadeIn(plan_fraction), run_time=0.8)
        self.wait(1.0)
        self.play(FadeOut(cap), run_time=0.4)
        layout.show_takeaway(
            self, "The arc is south of the boundary, while "
                  f"{100 * d['strategy_north_fraction']:.0f}% of space time goes north.",
            settle=1.0)
