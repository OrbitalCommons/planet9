"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2014-iorio-vp113"

class IorioVp1132014(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        lo,hi=d["published_range_au"]
        pl=Plot((0,360),(0,500),[0,90,180,270,360],[0,100,200,300,400,500],
                "direction around the orbital plane (degrees)","minimum distance (AU)",width=8.5,height=3.7,centre=(.2,.55))
        curve=pl.curve(d["longitude_deg"],d["bound_au"],P.ORANGE)
        band=pl.band(0,360,lo,hi,P.PURPLE)
        label=layout.label(f"paper: {lo:.0f}–{hi:.0f} AU for {d['mass_earth']:g} Earth masses",font_size=19,color=P.PURPLE).move_to([0,2.85,0])
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"Mars and Saturn together constrain the pull of a proposed distant planet.")
        self.play(FadeIn(band),FadeIn(label),run_time=1.3)
        cap=layout.say(self,"The purple band marks the paper's quoted range of lower distance bounds.",cap)
        self.play(Create(curve),run_time=3)
        cap=layout.say(self,"The computed bound varies with direction and sometimes falls below that range.",cap)
        dot=Dot(pl.p(d["min_longitude_deg"],d["minimum_au"]),radius=.08,color=P.RED)
        tag=layout.label(f"weakest: {d['minimum_au']:.1f} AU",font_size=18,color=P.RED).next_to(dot,DOWN,buff=.2)
        self.play(FadeIn(dot),FadeIn(tag),run_time=1)
        cap=layout.say(self,"The weakest direction is a miss, even though many directions give tighter bounds.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Weakest bound: {d['minimum_au']:.1f} AU; paper: {lo:.0f}–{hi:.0f} AU.",settle=1)
