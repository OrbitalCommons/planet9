"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2020-solar-sail-precursor"

class SolarSailPrecursor2020(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["trajectory"];t=[r["time_years"] for r in rows];r=[r["distance_au"] for r in rows]
        pl=Plot((0,max(t)*1.1),(0,max(r)*1.1),[0,1,2,3,4],[0,10,20,30,40],"elapsed years","distance from Sun (AU)",width=8.2,height=3.7,centre=(.4,.55))
        curve=pl.curve(t,r,P.TEAL)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"Sunlight can accelerate a very thin hollow shell away from the Sun.")
        self.play(Create(curve),run_time=3)
        cap=layout.say(self,"This radial model starts at rest and follows the shell outward.",cap)
        dot=Dot(pl.p(d["pluto_years"],d["pluto_distance_au"]),radius=.085,color=P.TEAL)
        pub=Dot(pl.p(d["published"],d["pluto_distance_au"]),radius=.06,color=P.PURPLE)
        label=layout.label(f"Pluto distance: {d['pluto_years']:.2f} years here; paper: {d['published']:.1f}",font_size=19,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(FadeIn(dot),FadeIn(pub),FadeIn(label),run_time=1)
        cap=layout.say(self,"The travel time to Pluto's distance is close to the paper's estimate.",cap)
        shell=layout.label(f"shell thickness: {1000*d['shell_m']:g} mm",font_size=18,color=P.SUBTLE).move_to([-2,1.65,0])
        self.play(FadeIn(shell),run_time=1)
        cap=layout.say(self,"The calculation leaves launch, steering and a usable payload unmodeled.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Radial flight to Pluto's distance: {d['pluto_years']:.2f} years; paper: {d['published']:.1f}.",settle=1)
