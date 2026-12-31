"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2015-periodic-extinctions"

class PeriodicExtinctions2015(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        x,y=d["curve_a_au"],d["curve_crossing_myr"]
        pl=Plot((min(x),max(x)),(0,max(y)*1.1),[min(x),d["reference_a_au"],max(x)], [0,d["published"],max(y)],
                "orbit size (AU)","plane-crossing interval (million years)",width=8.2,height=3.7,centre=(.4,.55),y_fmt="{:.1f}")
        curve=pl.curve(x,y,P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"The giant planets slowly rotate the proposed perturber's tilted orbit.")
        self.play(Create(curve),run_time=3)
        cap=layout.say(self,"A larger orbit takes longer to return to a crossing of the orbital plane.",cap)
        target=pl.hline(d["published"],P.PURPLE)
        label=layout.label(f"paper: {d['published']:.0f} million years",font_size=19,color=P.PURPLE).move_to([-2.3,2.8,0])
        model=layout.label(f"e = {d['reference_e']:g}; tilt = {d['reference_inclination_deg']:g}°",font_size=18,color=P.SUBTLE).move_to([3.4,2.8,0])
        self.play(Create(target),FadeIn(label),FadeIn(model),run_time=1.2)
        cap=layout.say(self,"The model was chosen to approach the proposed extinction cycle.",cap)
        point=Dot(pl.p(d["reference_a_au"],d["crossing_myr"]),radius=.08,color=P.GREEN)
        note=layout.label(f"computed: {d['crossing_myr']:.2f} million years",font_size=18,color=P.GREEN).move_to([.35,-.8,0])
        self.play(FadeIn(point),FadeIn(note),run_time=1)
        cap=layout.say(self,"Matching that orbital clock does not establish a link to extinction events.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Clock reproduced: {d['crossing_myr']:.2f} Myr; paper: {d['published']:.0f} Myr, not extinction evidence.",settle=1)
