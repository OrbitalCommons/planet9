"""Iorio Fig. 1: a fixed-direction tide, constrained by two signed rates."""
from manim import DOWN, UP, Create, FadeIn, FadeOut, Scene, VGroup
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2016-iorio-precession"


class Iorio2016(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        sat, orbit = d["saturn"], d["orbit"]
        self.add(paper.scene_header(CRATE))
        panels, curves, bands, labels = VGroup(), VGroup(), VGroup(), VGroup()
        specs = [
            (-3.25, [-4, 1], [-4, -2, 0, 1], "perihelion", "perihelion_mas_cy", P.BLUE),
            (3.25, [-0.6, 0.8], [-0.5, 0, 0.5], "orbital node", "node_mas_cy", P.ORANGE),
        ]
        for x, limits, ticks, title, key, colour in specs:
            plot = Plot([90, 270], limits, [90, 150, 210, 270], ticks,
                        "angle from perihelion (degrees)", "drift (mas per century)",
                        centre=(x, 0.4), width=5.1, height=3.8)
            bounds = sat["perihelion_bounds_mas_cy" if key == "perihelion_mas_cy"
                         else "node_bounds_mas_cy"]
            panels.add(plot)
            curves.add(plot.curve(sat["f_deg"], sat[key], colour))
            bands.add(plot.band(90, 270, bounds[0], bounds[1], P.TEAL, opacity=0.15))
            labels.add(layout.label(title, font_size=21, color=colour).move_to([x, 2.65, 0]))
        self.play(FadeIn(panels), FadeIn(labels), run_time=0.7)
        self.play(Create(curves), run_time=1.5)
        cap = layout.say(self, "A distant planet changes both Saturn's perihelion and its orbital plane.")
        self.play(FadeIn(bands), run_time=0.8)
        cap = layout.say(self, "Both drifts must stay inside the shaded measurement bands.", cap)
        cap = layout.say(self,
                         f"These curves hold the planet's node angle at {orbit['node_deg']:.0f} degrees.", cap)
        self.play(FadeOut(VGroup(panels, curves, bands, labels, cap)), run_time=0.5)

        # Show every contiguous allowed interval in each node row, including
        # the narrow disconnected pieces near the low-node upper-f boundary.
        plots, regions, titles = VGroup(), VGroup(), VGroup()
        for x, result in zip((-3.25, 3.25), d["maps"]):
            plot = Plot([100, 250], d["node_range_deg"], [100, 150, 200, 250],
                        [100, 110, 120], "angle from perihelion (degrees)",
                        "node angle (degrees)", centre=(x, 0.4), width=5.1, height=3.8)
            strips = VGroup()
            for edges, intervals in zip(result["node_edges_deg"], result["intervals_deg"]):
                for start, end in intervals:
                    strips.add(plot.band(start, end, edges[0], edges[1], P.TEAL, opacity=0.5))
            plots.add(plot)
            regions.add(strips)
            titles.add(layout.label(f"{result['mass_earth']:.0f} Earth masses",
                                     font_size=21, color=P.TEAL).move_to([x, 2.65, 0]))
        self.play(FadeIn(plots), FadeIn(titles), run_time=0.6)
        self.play(FadeIn(regions[0], lag_ratio=0.01), run_time=1.5)
        cap = layout.say(self, "Varying the orbital plane leaves this region where both measurements agree.")
        self.play(FadeIn(regions[1], lag_ratio=0.01), run_time=1.5)
        cap = layout.say(self, "A heavier planet narrows the allowed region, especially at low node angles.", cap)
        pub = d["published"]
        cap = layout.say(self,
                         f"The paper says roughly {pub['allowed_from_deg']:.0f}–"
                         f"{pub['allowed_to_deg']:.0f} degrees; its plot extends farther.", cap)
        cap = layout.say(self,
                         f"Our {orbit['mass_earth']:.0f}-Earth-mass region spans "
                         f"{d['allowed_from_deg']:.0f}–{d['allowed_to_deg']:.1f} degrees across the node range.", cap)
        cap = layout.say(self, "Saturn's exact input orbit is unprinted; we use its J2000 reference state.", cap)
        self.play(FadeOut(cap), VGroup(plots, regions, titles).animate.shift(UP * 0.4), run_time=0.5)
        layout.show_takeaway(self, "Saturn leaves a broad region of possible positions.")
