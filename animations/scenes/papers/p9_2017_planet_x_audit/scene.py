"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2017-planet-x-audit"

class PlanetXAudit2017(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        mine,theirs=d["period_changes_days"],d["published_period_changes_days"]
        pl=Plot((-5,35),(-.5,3.5),[-5,0,10,20,30],[],"change in orbital period (days)","",width=8.3,height=3.7,centre=(1,.55))
        names=VGroup(*[layout.label(n,font_size=18).move_to([-4.5,pl.p(0,3-i)[1],0]) for i,n in enumerate(d["bodies"])])
        p=VGroup(*[Dot(pl.p(v,3-i),color=P.PURPLE,radius=.075) for i,v in enumerate(theirs)])
        q=VGroup(*[Dot(pl.p(v,3-i),color=P.ORANGE,radius=.075) for i,v in enumerate(mine)])
        links=VGroup(*[Line(a.get_center(),b.get_center(),color=P.RED,stroke_width=2) for a,b in zip(p,q)])
        key=VGroup(layout.label("paper",font_size=19,color=P.PURPLE),layout.label("reconstruction",font_size=19,color=P.ORANGE)).arrange(RIGHT,buff=.6).move_to([1,2.9,0])
        self.play(FadeIn(pl),FadeIn(names),FadeIn(key),run_time=1)
        cap=layout.say(self,"This audit reconstructs a proposed close encounter with a large unseen planet.")
        self.play(FadeIn(p),run_time=1.5)
        cap=layout.say(self,"The paper predicts that Earth's orbital period would change dramatically.",cap)
        self.play(Create(links),FadeIn(q),run_time=2)
        cap=layout.say(self,"The reconstruction also changes Earth's year, but by substantially less.",cap)
        ours=layout.label(f"{d['earth_period_change_days']:.2f} days",font_size=19,color=P.ORANGE).next_to(q[2],DOWN,buff=.2)
        pub=layout.label(f"paper: {d['published']:.1f} days",font_size=19,color=P.PURPLE).next_to(p[2],UP,buff=.2)
        self.play(FadeIn(ours),FadeIn(pub),Indicate(links[2]),run_time=1.5)
        cap=layout.say(self,"The original geometry is incomplete, so this audit tests one interpretation.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Earth's period change: {d['earth_period_change_days']:.2f} days here; paper: {d['published']:.1f} days.",settle=1)
