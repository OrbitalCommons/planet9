"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2022-tess-matched-filter"

class TessMatchedFilter2022(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["objects"]
        pl=Plot((0,120),(-.5,2.5),[0,30,60,90,120],[],"horizontal image displacement (pixels)","",width=8.2,height=3.5,centre=(.9,.55))
        names=VGroup(*[layout.label(r["name"],font_size=19).move_to([-4.6,pl.p(0,2-i)[1],0]) for i,r in enumerate(rows)])
        dots=VGroup(*[Dot(pl.p(r["pixels"],2-i),radius=.08,color=P.ORANGE) for i,r in enumerate(rows)])
        lines=VGroup(*[Line(pl.p(0,2-i),dot.get_center(),color=P.ORANGE) for i,dot in enumerate(dots)])
        self.play(FadeIn(pl),FadeIn(names),run_time=1)
        cap=layout.say(self,"A moving-object filter must follow the right track across a stack of images.")
        self.play(Create(lines),FadeIn(dots),run_time=2)
        cap=layout.say(self,"The paper's approximate shift law predicts more motion for closer objects.",cap)
        pub=VGroup(*[Dot(pl.p(r["published_pixels"],2-i),radius=.07,color=P.PURPLE) for i,r in enumerate(rows)])
        key=layout.label("purple: paper's tabulated horizontal shifts",font_size=19,color=P.PURPLE).move_to([0,2.85,0])
        self.play(FadeIn(pub),FadeIn(key),run_time=1.5)
        cap=layout.say(self,"The approximation overshoots TG422 while staying close for the other targets.",cap)
        self.play(Indicate(dots[-1]),run_time=1)
        cap=layout.say(self,"This checks shifts, without testing real-image recovery or survey completeness.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"TG422: {d['tg422_pixels']:.1f} pixels here; paper: {d['published']:g} pixels.",settle=1)
