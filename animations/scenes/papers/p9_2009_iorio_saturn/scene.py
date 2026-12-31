"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2009-iorio-saturn"

class IorioSaturn2009(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows = d["directions"]
        top = len(rows) - 1
        pl = Plot((-2e-26, 5e-26), (-.5, top + .5), [-2e-26, 0, 2e-26, 4e-26], [],
                  "tidal strength K (per second squared)", "", width=8.2, height=3.5,
                  centre=(1.0,.55), x_fmt="{:.0e}")
        zero = pl.vline(0, P.SUBTLE)
        names = VGroup(*[layout.label(r["label"], font_size=18).move_to([-4.9,pl.p(0,top-i)[1],0]) for i,r in enumerate(rows)])
        self.play(FadeIn(pl), Create(zero), FadeIn(names), run_time=1)
        cap = layout.say(self, "Saturn's extra orbital turning can be translated into a tidal strength.")
        points = VGroup(*[Dot(pl.p(r["k_s2"],top-i),radius=.08,color=P.ORANGE) for i,r in enumerate(rows)])
        self.play(FadeIn(points[2:]), run_time=1.5)
        cap = layout.say(self, "The inferred strength depends on the direction assigned to the unseen body.", cap)
        # Row 0: the direction the paper printed before its last revision.
        pub = Dot(pl.p(d["published"],top),radius=.11,color=P.PURPLE)
        lab = layout.label(f"paper: {d['published']:.2e}",font_size=18,color=P.PURPLE).next_to(pub,UP,buff=.2)
        first = layout.label(f"computed: {d['k_before_v6']:.2e}",font_size=18,color=P.ORANGE).next_to(points[0],DOWN,buff=.2)
        self.play(FadeIn(pub),FadeIn(lab),run_time=1)
        self.play(FadeIn(points[0]),FadeIn(first),run_time=1.2)
        cap = layout.say(self, "At the direction the paper first printed, we recover its value.",cap)
        # Row 1: the Galactic Centre, as the last revision corrected it.
        connector = Line(points[0].get_center(),points[1].get_center(),color=P.RED)
        ours = layout.label(f"computed: {d['k_gc']:.2e}",font_size=18,color=P.ORANGE).move_to(pl.p(.3e-26,top-1.12),aligned_edge=LEFT)
        self.play(FadeOut(first),Create(connector),FadeIn(points[1]),run_time=1.5)
        cap = layout.say(self, "A later version corrected that direction to the Galactic Centre.",cap)
        self.play(FadeIn(ours),Indicate(points[1]),run_time=1.2)
        cap = layout.say(self, "There the sign flips, and the paper's value was not recomputed.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,"The published strength belongs to the direction first printed, not the Galactic Centre.",settle=1)
