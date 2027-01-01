"""Four Saturn-rate constraints and the sky-band dependence of Fig. 4."""
from manim import DOWN, UP, Create, Dot, FadeIn, FadeOut, Scene, VGroup
import p9_manim as P
from p9_manim import dataio, layout, paper, widgets
from p9_manim.plot import Plot

CRATE = "p9-2026-iorio-precession"


class Iorio2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        test = d["ratio_test"]
        plot = Plot([400, 1000], [0, 3], [400, 600, 800, 1000], [0, 1, 2, 3],
                    "distance from the Sun (AU)", "drift / allowed limit",
                    centre=(-0.7, 0.4), width=8.5, height=4.0)
        colours = [P.BLUE, P.ORANGE, P.PURPLE, P.TEAL]
        curves = VGroup(*[plot.curve(test["distance_au"], ys, c)
                         for ys, c in zip(test["ratios"], colours)])
        legend = VGroup(*[layout.label(name, font_size=18, color=c)
                         for name, c in zip(test["labels"], colours)]).arrange(DOWN, buff=0.2)
        legend.move_to([5.0, 1.2, 0])
        context = widgets.callout(f"{test['mass_earth']:.1f} Earth masses",
                                  ["best position", "in the sky band"], font_size=17)
        context.move_to([5.0, -0.8, 0])
        threshold = plot.hline(test["limit_ratio"], P.RED, stroke_width=2)
        self.play(FadeIn(plot), FadeIn(legend), FadeIn(context), run_time=0.7)
        self.play(Create(curves), run_time=1.6)
        cap = layout.say(self, "A distant planet changes four measurable features of Saturn's orbit.")
        self.play(Create(threshold), run_time=0.5)
        cap = layout.say(self, "Every curve must fall below the allowed limit.", cap)
        cap = layout.say(self, f"The paper widens its formal uncertainties by "
                         f"{d['error_inflation']:.0f} times before this test.", cap)
        self.play(FadeOut(VGroup(plot, curves, legend, context, threshold, cap)), run_time=0.5)

        for i, region in enumerate(d["regions"]):
            ra = region["ra_deg"]
            lo, hi = region["ra_range_deg"]
            ticks = [0, 90, 180, 270, 360] if i == 0 else [20, 30, 40, 50, 60]
            plot = Plot([lo, hi], [500, 950], ticks, [500, 650, 800, 950],
                        "right ascension (degrees)", "nearest allowed distance (AU)",
                        centre=(-0.7, 0.3), width=8.5, height=3.9)
            title = layout.label(region["name"], font_size=21, color=P.FG).move_to([-0.7, 2.95, 0])
            sky_limits = layout.label(
                f"declination {region['dec_range_deg'][0]:+.0f}° to {region['dec_range_deg'][1]:+.0f}°",
                font_size=17, color=P.SUBTLE).move_to([-0.7, 2.58, 0])
            curves, dots, boxes = VGroup(), VGroup(), VGroup()
            for case, colour, y in zip(region["cases"], [P.BLUE, P.ORANGE], [1.5, -0.4]):
                curves.add(plot.curve(ra, case["distance_profile_au"], colour))
                best = case["minimum"]
                dots.add(Dot(plot.p(best["ra_deg"], best["distance_au"]), radius=0.06, color=colour))
                boxes.add(widgets.callout(f"{case['mass_earth']:.1f} Earth masses",
                          [f"computed: {best['distance_au']:.0f} AU",
                           f"paper: ~{case['published_min_distance_au']:.0f} AU"],
                          title_color=colour, font_size=17).move_to([5.0, y, 0]))
            self.play(FadeIn(plot), FadeIn(title), FadeIn(sky_limits), run_time=0.6)
            self.play(Create(curves), FadeIn(boxes), run_time=1.4)
            self.play(FadeIn(dots), run_time=0.4)
            if i == 0:
                cap = layout.say(self, "Each direction uses the best declination inside the chosen sky band.")
            else:
                cap = layout.say(self, "This sky band gives closer limits, still below the paper's summary.")
            light = region["cases"][0]
            cap = layout.say(self, f"For {light['mass_earth']:.1f} Earth masses we find "
                             f"{light['minimum']['distance_au']:.0f} AU; the paper gives "
                             f"about {light['published_min_distance_au']:.0f} AU.", cap)
            if i == 0:
                self.play(FadeOut(VGroup(plot, curves, dots, boxes, title, sky_limits, cap)), run_time=0.5)
            else:
                cap = layout.say(self, "These bounds still need a fit to the full tracking data.", cap)
                self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(self, "Saturn's limit depends on which sky positions remain possible.")
