"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2022-selfgrav-disk"

class SelfgravDisk2022(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        pl=Plot((0,max(d["time_myr"])),(0,125),[0,1000,2000,3000,4000],[0,35,60,90,120],"elapsed time (million years)","closest solar approach (AU)",width=8.2,height=3.6,centre=(.4,.35))
        curve=pl.curve(d["time_myr"],d["perihelion_au"],P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"One massive disk member can slowly raise another body's closest solar approach.")
        self.play(Create(curve),run_time=3)
        cap=layout.say(self,"We follow one perturber and choose the starting phase that gives the largest lift.",cap)
        level=pl.hline(d["published"],P.PURPLE)
        label=layout.label(f"paper's disk ensemble: {d['published']:g} AU",font_size=19,color=P.PURPLE).move_to([0,2.85,0])
        self.play(Create(level),FadeIn(label),run_time=1)
        cap=layout.say(self,"The paper's full disk raises perihelia farther than this single-perturber model.",cap)
        tag=layout.label(f"reduced maximum: {d['q_max_au']:.2f} AU",font_size=19,color=P.ORANGE).move_to([1,1.3,0])
        self.play(FadeIn(tag),run_time=1)
        cap=layout.say(self,"The mechanism is illustrated, but this is not a reproduction of the disk ensemble.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Reduced maximum: {d['q_max_au']:.2f} AU; paper's disk: {d['published']:g} AU, not comparable.",settle=1)
