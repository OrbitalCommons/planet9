"""Measured observation geometry replaces the scalar displacement rule."""
from manim import Scene, VGroup, Dot, Circle, Line, Create, FadeIn, FadeOut, Transform
from p9_manim import dataio, layout, paper, theme as T
from p9_manim.plot import Plot

CRATE = "p9-2022-tess-matched-filter"


class TessMatchedFilter2022(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows = d["objects"]
        pl = Plot((0, 120), (-.5, 2.5), [0, 30, 60, 90, 120], [],
                  "horizontal image displacement (pixels)", "",
                  width=8.2, height=3.5, centre=(.9, .55))
        names = VGroup(*[layout.label(r["name"], font_size=19)
                        .move_to([-4.6, pl.p(0, 2-i)[1], 0]) for i, r in enumerate(rows)])
        dots = VGroup(*[Dot(pl.p(r["approximate_pixels"], 2-i), radius=.08, color=T.ORANGE)
                       for i, r in enumerate(rows)])
        lines = VGroup(*[Line(pl.p(0, 2-i), dot.get_center(), color=T.ORANGE)
                        for i, dot in enumerate(dots)])
        key = layout.label("orange: approximate distance rule", font_size=20,
                           color=T.ORANGE).move_to([0, 2.85, 0])
        self.play(FadeIn(pl), FadeIn(names), FadeIn(key), run_time=.8)
        self.play(Create(lines), FadeIn(dots), run_time=1.0)
        cap = layout.say(self, "The simple distance rule neglects where the object lies on the detector.")
        target_dots = VGroup(*[Dot(pl.p(r["pixels"], 2-i), radius=.08, color=T.BLUE)
                              for i, r in enumerate(rows)])
        target_lines = VGroup(*[Line(pl.p(0, 2-i), dot.get_center(), color=T.BLUE)
                               for i, dot in enumerate(target_dots)])
        target_key = layout.label("blue: public TESS and JPL geometry", font_size=20,
                                  color=T.BLUE).move_to(key)
        self.play(Transform(dots, target_dots), Transform(lines, target_lines),
                  Transform(key, target_key), run_time=2.0)
        cap = layout.say(self, "We project the object's positions through the observed detector geometry.", cap)
        rings = VGroup(*[Circle(radius=.13, color=T.PURPLE, stroke_width=2)
                         .move_to(pl.p(r["published_pixels"], 2-i)) for i, r in enumerate(rows)])
        paper_key = layout.label("purple rings: paper's nominal shifts", font_size=18,
                                 color=T.PURPLE).move_to([0, 2.35, 0])
        self.play(FadeIn(rings), FadeIn(paper_key), run_time=.7)
        cap = layout.say(self,
            f"TG422 moves {d['tg422_pixels']:.2f} pixels horizontally; the paper lists {d['published']:g}.", cap)
        cap = layout.say(self, "The paper does not publish its exact time mask.", cap)
        cap = layout.say(self, "This checks nominal tracks, not real-image recovery or survey completeness.", cap)
        self.play(FadeOut(cap), run_time=.3)
        layout.show_takeaway(self, "The observed geometry explains the displacement-rule miss.")
