"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2020-engineering-orbit"

class EngineeringOrbit2020(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        pl=Plot((0,12),(-.5,1.5),[0,3,6,9,12],[],"phase angle seen from Earth (degrees)","",width=8.4,height=3.1,centre=(.9,.7))
        names=VGroup(layout.label("geometric maximum",font_size=18).move_to([-4.7,pl.p(0,1)[1],0]),layout.label("paper's assumption",font_size=18).move_to([-4.7,pl.p(0,0)[1],0]))
        maximum=Line(pl.p(0,1),pl.p(d["maximum_phase_deg"],1),stroke_width=9,color=P.TEAL)
        assumed=Line(pl.p(0,0),pl.p(d["published_assumed_phase_deg"],0),stroke_width=9,color=P.RED)
        self.play(FadeIn(pl),FadeIn(names),run_time=1)
        cap=layout.say(self,"The phase angle is the Sun–planet–Earth angle.")
        self.play(Create(maximum),run_time=1.5)
        cap=layout.say(self,"From Earth, a distant planet can only show a very small phase angle.",cap)
        self.play(Create(assumed),run_time=1.5)
        label=layout.label(f"maximum: {d['maximum_phase_deg']:.3f}°; paper: {d['published_assumed_phase_deg']:g}°",font_size=19,color=P.SUBTLE).move_to([0,2.8,0])
        self.play(FadeIn(label),run_time=.7)
        cap=layout.say(self,"The phase angle assumed by the paper is larger than geometry permits.",cap)
        box=paper.result_readout("brightness formula",f"{d['magnitude']:.2f} mag",P.ORANGE).move_to([3.4,1.45,0])
        pub=layout.label(f"paper: {d['published']:.2f} mag",font_size=18,color=P.SUBTLE).next_to(box,DOWN,buff=.25)
        self.play(FadeIn(box),FadeIn(pub),run_time=1)
        cap=layout.say(self,"Even at that impossible phase, the formula misses the stated brightness.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,"The assumed phase is impossible, so this calculation does not establish an orbit.",settle=1)
