"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2024-neptune-discovery"

class NeptuneDiscovery2024(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        pl=Plot((0,20),(-.5,1.5),[0,5,10,15,20],[],"maximum sky displacement (milliarcseconds)","",width=8.2,height=3.4,centre=(.9,.6))
        names=VGroup(layout.label("RA × cos(dec)",font_size=19).move_to([-4.7,pl.p(0,1)[1],0]),layout.label("declination",font_size=19).move_to([-4.7,pl.p(0,0)[1],0]))
        dots=VGroup(Dot(pl.p(d["ra_mas"],1),color=P.ORANGE,radius=.09),Dot(pl.p(d["dec_mas"],0),color=P.ORANGE,radius=.09))
        self.play(FadeIn(pl),FadeIn(names),run_time=1)
        cap=layout.say(self,"This historical study also asks how much Pluto shifts Neptune's apparent position.")
        self.play(FadeIn(dots),run_time=1.5)
        cap=layout.say(self,"Paired integrations with and without Pluto isolate that small projected displacement.",cap)
        pub=VGroup(Dot(pl.p(d["published"],1),color=P.PURPLE,radius=.06),Dot(pl.p(d["published_dec_mas"],0),color=P.PURPLE,radius=.06))
        key=layout.label(f"paper's graph-read extrema over {d['span_years']:g} years",font_size=19,color=P.PURPLE).move_to([0,2.85,0])
        self.play(FadeIn(pub),FadeIn(key),run_time=1)
        cap=layout.say(self,"The extrema agree with approximate values read from the paper's figure.",cap)
        self.play(Indicate(dots[0]),run_time=1)
        cap=layout.say(self,"This tests Pluto's perturbation; Neptune's historical discovery fit is not rerun.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Projected RA shift: {d['ra_mas']:.1f} mas; paper: about {d['published']:g} mas.",settle=1)
