"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-pulsar-orbit"

class PulsarOrbit2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["curve"]
        pl=Plot((0,700),(1e-21,1e-18),[0,100,300,500,700],[1e-21,1e-20,1e-19,1e-18],"circular orbit radius (AU)","observer acceleration / c (per second)",width=8.2,height=3.6,centre=(.4,.35),y_log=True,y_fmt="{:.0e}")
        curve=pl.curve([r["distance_au"] for r in rows],[r["acceleration_over_c"] for r in rows],P.TEAL)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"An unseen companion accelerates the observer and changes pulsar timing.")
        self.play(Create(curve),run_time=2.5)
        label=layout.label(f"circular model: {d['mass_earth']:g} Earth masses",font_size=19,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(FadeIn(label),run_time=1)
        cap=layout.say(self,"For a fixed planet mass, the reference acceleration weakens with distance.",cap)
        point=Dot(pl.p(d["distance_au"],d["acceleration_over_c"]),radius=.085,color=P.ORANGE)
        self.play(FadeIn(point),run_time=1)
        cap=layout.say(self,"Its changing acceleration carries more orbital information than acceleration alone.",cap)
        note=layout.label(f"reference: {d['acceleration_over_c']:.2e}; paper: {d['published']:.1e} per second",font_size=18,color=P.SUBTLE).move_to([0,2.48,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"This checks a signal amplitude, not the paper's observational mass limits.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Reference acceleration/c: {d['acceleration_over_c']:.2e}; paper: {d['published']:.1e} per second.",settle=1)
