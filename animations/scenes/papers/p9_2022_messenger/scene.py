"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2022-messenger"

class Messenger2022(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["curve"]
        pl=Plot((0,650),(0,80),[0,300,600],[0,20,40,60,80],"starting distance (AU)","travel time to Earth distance (years)",width=8.3,height=3.7,centre=(.4,.35))
        curve=pl.curve([r["distance_au"] for r in rows],[r["time_years"] for r in rows],P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"Could an interstellar meteoroid have travelled from a distant planetary encounter?")
        self.play(Create(curve),run_time=2.5)
        cap=layout.say(self,"This radial model works backward from the stated speed near Earth.",cap)
        pts=VGroup(*[Dot(pl.p(x,y),radius=.08,color=P.PURPLE) for x,y in zip(d["published_distances_au"],[d["published_300au_years"],d["published"]])])
        key=layout.label(f"paper's full-model times; impact speed {d['speed_kms']:g} km/s",font_size=19,color=P.PURPLE).move_to([0,2.85,0])
        self.play(FadeIn(pts),FadeIn(key),run_time=1.5)
        cap=layout.say(self,"The purple points include effects that this radial calculation omits.",cap)
        note=layout.label(f"outer start: {d['flight_years']:.1f} years here; paper: {d['published']:g}",font_size=19,color=P.ORANGE).move_to([0,2.48,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"Travel time alone cannot tie the meteoroid's arrival direction to Planet9.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,"The radial travel time is context, not a fit to the proposed encounter.",settle=1)
