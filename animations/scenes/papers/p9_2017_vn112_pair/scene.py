"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, FadeIn, FadeOut, Indicate, UP, DOWN)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2017-vn112-pair"

class Vn112Pair2017(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        values, pub = d["separations_deg"],d["published_separations_deg"]
        pl=Plot((0,16),(-.5,2.5),[0,4,8,12,16],[],"angular separation (degrees)","",width=8,height=3.4,centre=(1,.55))
        names=VGroup(*[layout.label(n,font_size=18).move_to([-4.7,pl.p(0,2-i)[1],0]) for i,n in enumerate(["perihelion directions","orbital poles","perihelion velocities"])])
        dots=VGroup(*[Dot(pl.p(v,2-i),radius=.085,color=P.GREEN) for i,v in enumerate(values)])
        papers=VGroup(*[Dot(pl.p(v,2-i),radius=.045,color=P.PURPLE) for i,v in enumerate(pub)])
        self.play(FadeIn(pl),FadeIn(names),run_time=1)
        cap=layout.say(self,"These objects travel on similar planes and point toward similar perihelia.")
        self.play(FadeIn(dots),run_time=1.5)
        cap=layout.say(self,"The printed orbital elements reproduce the broad similarity of their directions.",cap)
        self.play(FadeIn(papers),run_time=1)
        cap=layout.say(self,"The paper quotes the pole separation to three thousandths of a degree.",cap)
        zoom=Plot((4.045,4.075),(0,1),[4.05,4.06,4.07],[],"orbital-pole separation (degrees)","",width=9,height=2.2,centre=(.35,.6),x_fmt="{:.3f}")
        band=zoom.band(d["published"]-d["published_sigma_deg"],d["published"]+d["published_sigma_deg"],0,1,P.PURPLE)
        label=layout.label(f"paper: {d['published']:.4f} ± {d['published_sigma_deg']:.4f}°",font_size=19,color=P.PURPLE).move_to([0,2.45,0])
        # The paper prints its two orbits at dates 200 days apart.
        mixed=Dot(zoom.p(d["mixed_epoch_pole_deg"],.5),radius=.09,color=P.SUBTLE)
        mixed_label=layout.label(f"dates 200 days apart: {d['mixed_epoch_pole_deg']:.4f}°",font_size=19,color=P.SUBTLE).next_to(mixed,DOWN,buff=.25)
        mine=Dot(zoom.p(d["pole_deg"],.5),radius=.09,color=P.ORANGE)
        ours=layout.label(f"same date: {d['pole_deg']:.4f}°",font_size=19,color=P.ORANGE).next_to(mine,UP,buff=.25)
        self.play(FadeOut(VGroup(pl,names,dots,papers)),run_time=.5)
        self.play(FadeIn(zoom),FadeIn(band),FadeIn(label),run_time=.5)
        self.play(FadeIn(mixed),FadeIn(mixed_label),run_time=1)
        cap=layout.say(self,"Its two printed orbits are dated 200 days apart, and that misses.",cap)
        self.play(FadeIn(mine),FadeIn(ours),run_time=1)
        self.play(Indicate(mine),run_time=.8)
        cap=layout.say(self,"With both orbits at one date, from the authors' next paper, it agrees.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Pole separation: {d['pole_deg']:.4f}° here; paper: {d['published']:.4f}°.",settle=1)
