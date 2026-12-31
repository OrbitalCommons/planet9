"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2009-iorio-saturn"

class IorioSaturn2009(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows = d["directions"]
        pl = Plot((-2e-26, 5e-26), (-.5, 2.5), [-2e-26, 0, 2e-26, 4e-26], [],
                  "tidal strength K (per second squared)", "", width=8.2, height=3.5,
                  centre=(1.0,.55), x_fmt="{:.0e}")
        zero = pl.vline(0, P.SUBTLE)
        names = VGroup(*[layout.label(r["label"], font_size=18).move_to([-4.9,pl.p(0,2-i)[1],0]) for i,r in enumerate(rows)])
        self.play(FadeIn(pl), Create(zero), FadeIn(names), run_time=1)
        cap = layout.say(self, "Saturn's extra orbital turning can be translated into a tidal strength.")
        points = VGroup(*[Dot(pl.p(r["k_s2"],2-i),radius=.08,color=P.ORANGE) for i,r in enumerate(rows)])
        self.play(FadeIn(points[1:]), run_time=1.5)
        cap = layout.say(self, "The inferred strength depends on the direction assigned to the unseen body.", cap)
        self.play(FadeIn(points[0]), run_time=1)
        pub = Dot(pl.p(d["published"],2),radius=.08,color=P.PURPLE)
        connector = Line(points[0].get_center(),pub.get_center(),color=P.RED)
        lab = layout.label(f"paper: {d['published']:.2e}",font_size=18,color=P.PURPLE).next_to(pub,UP,buff=.2)
        self.play(Create(connector),FadeIn(pub),FadeIn(lab),run_time=1.5)
        cap = layout.say(self, "Toward the Galactic Centre, our calculation has the opposite sign.",cap)
        ours = layout.label(f"computed: {d['k_gc']:.2e}",font_size=18,color=P.ORANGE).next_to(points[0],DOWN,buff=.22)
        self.play(FadeIn(ours),Indicate(points[0]),run_time=1.2)
        cap = layout.say(self, "A positive mass cannot supply a negative tidal strength in this model.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,"The Galactic Centre interpretation fails the sign check.",settle=1)
