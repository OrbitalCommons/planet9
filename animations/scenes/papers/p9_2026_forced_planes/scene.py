"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-forced-planes"

class ForcedPlanes2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["groups"]
        high=max(max(r["laplace_deg"],r["invariable_deg"],r["neptune_deg"],r["published_laplace_deg"]) for r in rows)*1.2
        pl=Plot((0,high),(-.5,len(rows)-.5),[0,2,4,6,8,10],[],"separation from measured mean plane (degrees)","",width=8.2,height=3.5,centre=(.9,.35))
        names=VGroup(*[layout.label(r["group"],font_size=18).move_to([-4.7,pl.p(0,len(rows)-1-i)[1],0]) for i,r in enumerate(rows)])
        laplace=VGroup(*[Dot(pl.p(r["laplace_deg"],len(rows)-1-i),radius=.085,color=P.TEAL) for i,r in enumerate(rows)])
        others=VGroup(*[Dot(pl.p(r[k],len(rows)-1-i),radius=.055,color=color) for i,r in enumerate(rows) for k,color in [("invariable_deg",P.ORANGE),("neptune_deg",P.PURPLE)]])
        self.play(FadeIn(pl),FadeIn(names),run_time=1)
        cap=layout.say(self,"A measured mean plane can be compared with several gravitational reference planes.")
        self.play(FadeIn(laplace),run_time=1.5)
        key=layout.label("teal: forced plane; orange: invariable; purple: Neptune",font_size=18,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(FadeIn(others),FadeIn(key),run_time=1.5)
        cap=layout.say(self,"The choice of reference plane changes how far each group appears tilted.",cap)
        cap=layout.say(self,"The measured mean planes are inputs from the paper, not new fits to the objects.",cap)
        note=layout.label(f"first forced-plane separation: {d['laplace_separation_deg']:.2f}°; paper: {d['published']:.2f}°",font_size=18,color=P.SUBTLE).move_to([0,2.48,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"The first separation differs from print but fits the allowed model uncertainty.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Reference-plane separation: {d['laplace_separation_deg']:.2f}°; paper: {d['published']:.2f}°.",settle=1)
