"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2018-cmb-optical"

class CmbOptical2018(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["surveys"]
        pl=Plot((0,3600),(-.5,2.5),[0,1000,2000,3000],[],"detection distance for a Neptune-like body (AU)","",width=8.5,height=3.5,centre=(.9,.55))
        names=VGroup(*[layout.label(r["survey"],font_size=19).move_to([-4.7,pl.p(0,2-i)[1],0]) for i,r in enumerate(rows)])
        dots=VGroup(*[Dot(pl.p(r["neptune_au"],2-i),radius=.09,color=P.TEAL) for i,r in enumerate(rows)])
        bars=VGroup(*[Line(pl.p(0,2-i),dot.get_center(),stroke_width=4,color=P.TEAL) for i,dot in enumerate(dots)])
        self.play(FadeIn(pl),FadeIn(names),run_time=1)
        cap=layout.say(self,"A cold planet emits millimetre light that cosmic-background surveys can detect.")
        self.play(Create(bars),FadeIn(dots),run_time=2)
        cap=layout.say(self,"Lower flux thresholds let the same thermal model be seen farther away.",cap)
        published=VGroup(*[Dot(pl.p(r["published_neptune_au"],2-i),radius=.08,color=P.PURPLE) for i,r in enumerate(rows)])
        key=layout.label("purple: paper's approximate figure values",font_size=19,color=P.PURPLE).move_to([.5,2.85,0])
        self.play(FadeIn(published),FadeIn(key),run_time=1.5)
        cap=layout.say(self,"The graph-read distances in the paper are consistently larger than these calculations.",cap)
        tag=layout.label(f"CMB-S4: {d['s4_neptune_au']:.0f} AU here",font_size=19,color=P.TEAL).next_to(dots[-1],UP,buff=.2)
        self.play(FadeIn(tag),Indicate(dots[-1]),run_time=1)
        cap=layout.say(self,"This is a model-dependent detection horizon, not a discovered planet.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"CMB-S4 Neptune horizon: {d['s4_neptune_au']:.0f} AU; paper: about {d['published']:.0f} AU.",settle=1)
