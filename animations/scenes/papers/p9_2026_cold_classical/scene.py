"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-cold-classical"

class ColdClassical2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["size_bins"]
        pl=Plot((5,300),(1e-5,.001),[5,10,30,100,300],[1e-5,.0001,.001],"representative diameter (km)","mass per size bin (Earth masses)",width=7.1,height=3.7,centre=(-1.75,.55),x_log=True,y_log=True,y_fmt="{:.0e}")
        dots=VGroup(*[Dot(pl.p(r["diameter_km"],r["mass_earth"]),radius=.07,color=P.ORANGE) for r in rows])
        curve=pl.curve([r["diameter_km"] for r in rows],[r["mass_earth"] for r in rows],P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"The cold belt's size distribution sets the mass available to stir its orbits.")
        self.play(Create(curve),FadeIn(dots),run_time=2)
        cap=layout.say(self,"Integrating the adopted distribution assigns mass to each diameter bin.",cap)
        box=paper.result_readout("integrated belt mass",f"{d['belt_mass_earth']:.4f} Earth masses",P.ORANGE).move_to([4.3,1,0])
        pub=layout.label(f"paper: {d['published']:.4f}",font_size=18,color=P.SUBTLE).next_to(box,DOWN,buff=.2)
        self.play(FadeIn(box),FadeIn(pub),run_time=1)
        cap=layout.say(self,"The integrated mass falls below the paper's adopted cold-belt mass.",cap)
        note=layout.label(f"self-stirred rms tilt: {d['self_stirred_i_deg']:.3f}°",font_size=18,color=P.SUBTLE).move_to([4.3,-1,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"This mass and stirring check does not rerun the paper's full perturber grid.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Belt mass: {d['belt_mass_earth']:.4f}; paper: {d['published']:.4f} Earth masses.",settle=1)
