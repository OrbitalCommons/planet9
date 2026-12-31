"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2023-axion-star"

class AxionStar2023(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["mass_curve"]
        pl=Plot((1e-11,1e-8),(.01,1000),[1e-11,1e-10,1e-9,1e-8],[.01,1,100,1000],"particle mass (eV)","maximum star mass (Earth masses)",width=7.4,height=3.7,centre=(-1.6,.55),x_log=True,y_log=True,x_fmt="{:.0e}")
        curve=pl.curve([r["particle_mass_ev"] for r in rows],[r["maximum_mass_earth"] for r in rows],P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"A hypothetical axion-like particle can form a compact object in this conditional model.")
        self.play(Create(curve),run_time=2.5)
        cap=layout.say(self,"The assumed cosmic abundance links particle mass to the largest stable object.",cap)
        line=pl.hline(d["target_mass_earth"],P.PURPLE)
        dot=Dot(pl.p(d["particle_mass_ev"],d["target_mass_earth"]),radius=.08,color=P.TEAL)
        target=layout.label(f"proposed mass: {d['target_mass_earth']:g} Earth masses",font_size=19,color=P.PURPLE).move_to([0,2.85,0])
        self.play(Create(line),FadeIn(dot),FadeIn(target),run_time=1.5)
        cap=layout.say(self,"Solving for the proposed planetary mass selects a particle model and a radius.",cap)
        box=paper.result_readout("conditional radius",f"{d['radius_km']:.0f} km",P.GREEN).move_to([4.3,.8,0])
        pub=layout.label(f"paper: {d['published']:.0f} km",font_size=18,color=P.SUBTLE).next_to(box,DOWN,buff=.2)
        self.play(FadeIn(box),FadeIn(pub),run_time=1)
        cap=layout.say(self,"The radius calculation agrees, but neither the particles nor the object are detected.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Conditional radius: {d['radius_km']:.0f} km here; paper: {d['published']:.0f} km.",settle=1)
