"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2018-similar-orbits"

class SimilarOrbits2018(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["orbits"]
        pl=Plot((0,350),(-.5,2.5),[0,100,200,300],[],"distance from Sun (AU)","",width=8,height=3.4,centre=(1,.55))
        names=VGroup(*[layout.label(r["name"],font_size=18).move_to([-4.7,pl.p(0,2-i)[1],0]) for i,r in enumerate(rows)])
        spans=VGroup(*[Line(pl.p(r["q_au"],2-i),pl.p(r["aphelion_au"],2-i),stroke_width=6,color=P.GREEN) for i,r in enumerate(rows)])
        self.play(FadeIn(pl),FadeIn(names),run_time=1)
        cap=layout.say(self,"These observed orbits reach similar nearest and farthest distances from the Sun.")
        self.play(Create(spans),run_time=2)
        cap=layout.say(self,"Random comparison groups ask whether that resemblance is unusual.",cap)
        zoom=Plot((.00005,.03),(-.5,1.5),[.0001,.001,.01],[],"fraction of closer random groups","",width=8,height=3.2,centre=(1,.55),x_log=True,x_fmt=lambda v:f"{100*v:g}%")
        heads=VGroup(*[layout.label(["size, shape, tilt","orbit size only"][i],font_size=19).move_to([-4.5,zoom.p(.001,1-i)[1],0]) for i,r in enumerate(d["metrics"])])
        computed=VGroup(*[Dot(zoom.p(r["fraction"],1-i),radius=.085,color=P.ORANGE) for i,r in enumerate(d["metrics"])])
        published=VGroup(*[Dot(zoom.p(r["published"],1-i),radius=.085,color=P.PURPLE) for i,r in enumerate(d["metrics"])])
        key=VGroup(layout.label("computed",font_size=19,color=P.ORANGE),layout.label("paper",font_size=19,color=P.PURPLE)).arrange(RIGHT,buff=.6).move_to([1,2.8,0])
        self.play(FadeOut(VGroup(pl,names,spans)),run_time=.5)
        self.play(FadeIn(zoom),FadeIn(heads),FadeIn(key),run_time=.5)
        self.play(FadeIn(computed),FadeIn(published),run_time=1.5)
        cap=layout.say(self,"Including orbit shape and tilt changes the probability from using orbit size alone.",cap)
        self.play(Indicate(computed[0]),run_time=1)
        cap=layout.say(self,"Our independent orbital clones do not recover the paper's smaller probability.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Full metric: {100*d['fraction']:.3f}%; paper: {100*d['published']:.3f}%.",settle=1)
