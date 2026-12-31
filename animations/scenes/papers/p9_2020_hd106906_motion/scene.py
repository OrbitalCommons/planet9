"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2020-hd106906-motion"

class Hd106906Motion2020(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        pl=Plot((0,3),(-.5,1.5),[0,1,2,3],[],"projected speed (km/s)","",width=8.2,height=3.4,centre=(.9,.55))
        names=VGroup(layout.label("linear astrometry fit",font_size=18).move_to([-4.6,pl.p(0,1)[1],0]),layout.label("paper's orbit model",font_size=18).move_to([-4.6,pl.p(0,0)[1],0]))
        mine=Dot(pl.p(d["speed_kms"],1),radius=.09,color=P.GREEN)
        error=Line(pl.p(d["speed_kms"]-d["speed_sigma_kms"],1),pl.p(d["speed_kms"]+d["speed_sigma_kms"],1),color=P.GREEN,stroke_width=5)
        self.play(FadeIn(pl),FadeIn(names),run_time=1)
        cap=layout.say(self,"An imaged planet around another star offers an external analogue to Planet9.")
        self.play(Create(error),FadeIn(mine),run_time=1.5)
        cap=layout.say(self,"A straight-line fit to its measured motion gives a slow projected speed.",cap)
        pub=Dot(pl.p(d["published"],0),radius=.09,color=P.PURPLE)
        pub_error=Line(pl.p(d["published"]-d["published_sigma_kms"],0),pl.p(d["published"]+d["published_sigma_kms"],0),color=P.PURPLE,stroke_width=5)
        self.play(Create(pub_error),FadeIn(pub),run_time=1.5)
        cap=layout.say(self,"The simple fit agrees with the projected speed from the paper's orbital model.",cap)
        escape=pl.vline(d["escape_kms"],P.ORANGE)
        label=layout.label(f"escape speed: {d['escape_kms']:.2f} km/s",font_size=19,color=P.ORANGE).move_to([1,2.85,0])
        self.play(Create(escape),FadeIn(label),run_time=1.2)
        cap=layout.say(self,"Unknown line-of-sight motion prevents this alone from proving a bound orbit.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Projected speed: {d['speed_kms']:.2f} km/s; paper: {d['published']:.1f} ± {d['published_sigma_kms']:.1f}.",settle=1)
