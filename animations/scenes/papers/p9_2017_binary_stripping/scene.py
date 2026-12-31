"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2017-binary-stripping"

class BinaryStripping2017(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        pl=Plot((.0001,.1),(-.5,2.5),[.0001,.001,.01,.1],[],"fraction of random pairs", "",width=8,height=3.5,centre=(1,.55),x_log=True,x_fmt=lambda v:f"{100*v:g}%")
        keys=["pole_probability","perihelion_probability","joint_probability"]
        labels=VGroup(*[layout.label(t,font_size=18).move_to([-4.65,pl.p(.001,2-i)[1],0]) for i,t in enumerate(["similar orbital poles","similar perihelia","both together"])])
        dots=VGroup(*[Dot(pl.p(d[k],2-i),radius=.08,color=P.ORANGE) for i,k in enumerate(keys)])
        self.play(FadeIn(pl),FadeIn(labels),run_time=1)
        cap=layout.say(self,"A stripped binary might leave two bodies on unusually similar orbits.")
        self.play(FadeIn(dots[:2]),run_time=1.5)
        cap=layout.say(self,"The Monte Carlo asks how often random pairs show either kind of alignment.",cap)
        self.play(FadeIn(dots[2]),run_time=1)
        product=Dot(pl.p(d["independent_product"],0),radius=.07,color=P.SUBTLE)
        product_label=layout.label("if independent",font_size=18,color=P.SUBTLE).next_to(product,DOWN,buff=.25)
        self.play(FadeIn(product),FadeIn(product_label),run_time=1)
        cap=layout.say(self,"The joint frequency exceeds the product, so the two alignments are not independent.",cap)
        limit=pl.vline(d["published"],P.PURPLE,y_from=-.35,y_to=.55)
        limit_label=layout.label(f"paper: below {100*d['published']:.2f}%",font_size=18,color=P.PURPLE).move_to([2,2.85,0])
        self.play(Create(limit),FadeIn(limit_label),run_time=1)
        cap=layout.say(self,"The joint-probability limit is missed, and the binary-disruption simulation is not rerun.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Joint chance: {100*d['joint_probability']:.3f}%; paper: below {100*d['published']:.2f}%.",settle=1)
