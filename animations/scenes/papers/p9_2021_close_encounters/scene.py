"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2021-close-encounters"

class CloseEncounters2021(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["census"]
        pl=Plot((0,900),(0,45),[0,300,600,900],[0,10,20,30,40],"aphelion cut (AU)","objects below the cut",width=8.2,height=3.7,centre=(.4,.35))
        curve=pl.curve([r["aphelion_au"] for r in d["cumulative"]],[r["count"] for r in d["cumulative"]],P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"Before searching for unseen encounters, we check the paper's tabulated sample.")
        self.play(Create(curve),run_time=2.5)
        cap=layout.say(self,"Raising the allowed farthest distance includes more of the observed orbits.",cap)
        dots=VGroup(*[Dot(pl.p(r["aphelion_cut_au"],r["published"]),radius=.08,color=P.PURPLE) for r in rows])
        key=layout.label("purple: paper's quoted census",font_size=19,color=P.PURPLE).move_to([0,2.85,0])
        self.play(FadeIn(dots),FadeIn(key),run_time=1.5)
        cap=layout.say(self,"Some quoted counts disagree with the orbital elements printed in the same paper.",cap)
        first=rows[0]
        note=layout.label(f"below {first['aphelion_cut_au']:g} AU: {first['count']} here; paper: {first['published']}",font_size=19,color=P.ORANGE).move_to([0,2.48,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"This census audit does not repeat the random search or identify an unseen planet.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"First census cut: {d['count_below_300']} objects here; paper: {d['published']}.",settle=1)
