"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2018-lsst-detectability"

class LsstDetectability2018(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        pl=Plot((0,1),(-.5,2.5),[0,.25,.5,.75,1],[],"fraction of later-model predicted planets","",width=8,height=3.4,centre=(1,.55),x_fmt=lambda v:f"{v:.0%}")
        levels=[("all predictions",1.0), ("inside footprint",d["footprint_fraction"]),("detectable",d["detected_fraction"])]
        bars=VGroup(*[Line(pl.p(0,2-i),pl.p(v,2-i),stroke_width=14,color=P.PURPLE if i else P.SUBTLE) for i,(_,v) in enumerate(levels)])
        names=VGroup(*[layout.label(t,font_size=18).move_to([-4.7,pl.p(0,2-i)[1],0]) for i,(t,_) in enumerate(levels)])
        self.play(FadeIn(pl),FadeIn(names),Create(bars[0]),run_time=1.5)
        cap=layout.say(self,"We test the survey on a later population of predicted Planet9 orbits.")
        self.play(Create(bars[1]),run_time=1.5)
        cap=layout.say(self,"Its footprint removes much of that population before brightness is considered.",cap)
        self.play(Create(bars[2]),run_time=1.5)
        tag=layout.label(f"{d['detected_fraction']:.1%} at magnitude {d['depth_mag']:g}",font_size=19,color=P.PURPLE).next_to(bars[2],DOWN,buff=.25)
        self.play(FadeIn(tag),run_time=.8)
        cap=layout.say(self,"Nearly every prediction inside the footprint is bright enough for this depth.",cap)
        note=layout.label(f"paper: {d['published']:.0%} of the sky, not this population",font_size=19,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"The paper's sky fraction has a different denominator and cannot score this model.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Later population detected: {d['detected_fraction']:.1%}; no like-for-like paper comparison.",settle=1)
