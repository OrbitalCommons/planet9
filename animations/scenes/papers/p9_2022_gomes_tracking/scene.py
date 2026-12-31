"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2022-gomes-tracking"

class GomesTracking2022(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["sky"]
        pl=Plot((0,360),(-90,90),[0,90,180,270,360],[-90,-45,0,45,90],"ecliptic longitude (degrees)","ecliptic latitude (degrees)",width=7.5,height=3.6,centre=(-1.5,.55))
        dots=VGroup(*[Dot(pl.p(r["longitude_deg"],r["latitude_deg"]),radius=.025,color=P.ORANGE if r["mass_sigma_earth"]>d["median_mass_sigma"] else P.TEAL) for r in rows])
        key=layout.label("teal: lower uncertainty; orange: higher uncertainty",font_size=18,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"Planetary tracking responds differently to an unseen mass in different sky directions.")
        self.play(FadeIn(dots),FadeIn(key),run_time=2)
        cap=layout.say(self,"This forecast includes the adopted uncertainty from the Kuiper belt.",cap)
        box=paper.result_readout(f"worst at {d['reference_distance_au']:g} AU",f"{d['maximum_mass_sigma']:.2f} Earth masses",P.ORANGE).move_to([4.7,.9,0])
        pub=layout.label(f"paper: {d['published']:.2f}",font_size=18,color=P.SUBTLE).next_to(box,DOWN,buff=.2)
        self.play(FadeIn(box),FadeIn(pub),run_time=1)
        cap=layout.say(self,"The worst-direction mass uncertainty still exceeds the paper's forecast.",cap)
        self.play(Indicate(box,scale_factor=1.03),run_time=1.5)
        cap=layout.say(self,"Unspecified observation and ring-prior details limit a closer reproduction.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Maximum mass uncertainty: {d['maximum_mass_sigma']:.2f}; paper: {d['published']:.2f} Earth masses.",settle=1)
