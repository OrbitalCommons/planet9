"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-pulsar-accelerometer"

class PulsarAccelerometer2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        pl=Plot((0,.5),(-.5,2.5),[0,.1,.2,.3,.4,.5],[],"local mass-detection reach (parsecs)","",width=8.2,height=3.5,centre=(.9,.35))
        names=VGroup(*[layout.label(f"{f:.0%} of sky",font_size=19).move_to([-4.7,pl.p(0,2-i)[1],0]) for i,f in enumerate(d["sky_fractions"])])
        mine=VGroup(*[Dot(pl.p(r,2-i),radius=.085,color=P.TEAL) for i,r in enumerate(d["reaches_pc"])])
        pub=VGroup(*[Dot(pl.p(r,2-i),radius=.06,color=P.PURPLE) for i,r in enumerate(d["published_reaches_pc"])])
        self.play(FadeIn(pl),FadeIn(names),run_time=1)
        cap=layout.say(self,"Pulsars can constrain acceleration of the observer toward a nearby unseen mass.")
        self.play(FadeIn(mine),run_time=1.5)
        run="recomputed ensemble" if d["archived"]["rerun"] else "archived ensemble"
        label=layout.label(f"{run}; local mass {d['reference_mass_solar']:g} solar masses",font_size=18,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(FadeIn(label),FadeIn(pub),run_time=1)
        cap=layout.say(self,"The source-level ensemble feeds a newly computed local detection reach.",cap)
        cap=layout.say(self,"Purple points show the paper's reach at the same sky-coverage fractions.",cap)
        self.play(Indicate(mine[0], color=P.TEAL), run_time=1.5)
        cap=layout.say(self,"This observer-only local-mass forecast is not a Planet9 orbital fit.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Half-sky reach: {d['reach_pc']:.3f} pc here; paper: {d['published']:.3f} pc.",settle=1)
