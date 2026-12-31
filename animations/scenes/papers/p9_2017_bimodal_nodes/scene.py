"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2017-bimodal-nodes"

class BimodalNodes2017(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["nodes"];lo,hi=d["published_avoided_range_au"]
        pl=Plot((10,1000),(10,1000),[10,100,1000],[10,100,1000],"ascending node (AU)","descending node (AU)",width=6.7,height=3.7,centre=(-1.75,.5),x_log=True,y_log=True)
        points=VGroup(*[Dot(pl.p(r["ascending_au"],r["descending_au"]),radius=.05,color=P.GREEN) for r in rows])
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"Each point shows both plane-crossing distances for an orbit in Table 1.")
        self.play(FadeIn(points,lag_ratio=.05),run_time=2)
        band=VGroup(pl.band(lo,hi,10,1000,P.PURPLE),pl.band(10,1000,lo,hi,P.PURPLE))
        label=layout.label(f"paper's avoided range: {lo:.0f}–{hi:.0f} AU",font_size=18,color=P.PURPLE).move_to([-.8,2.85,0])
        self.play(FadeIn(band),FadeIn(label),run_time=1.3)
        cap=layout.say(self,"The paper associates a sparse range of crossing distances with unseen perturbers.",cap)
        box=paper.result_readout("literal uncertainty cut",str(d["selected_count"]),P.ORANGE).move_to([4.3,1,0])
        note=layout.label(f"paper: {d['published']} objects",font_size=19,color=P.SUBTLE).next_to(box,DOWN,buff=.25)
        self.play(FadeIn(box),FadeIn(note),run_time=1)
        cap=layout.say(self,"The printed cut misses the quoted count for the full catalogue.",cap)
        named=layout.label(f"named exclusions: {d['named_exclusion_count']}",font_size=18,color=P.SUBTLE).next_to(note,DOWN,buff=.3)
        self.play(FadeIn(named),run_time=.8)
        cap=layout.say(self,"The named exclusions recover that count, but they are a different selection rule.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Literal cut: {d['selected_count']} objects; paper: {d['published']}, recovered only by named exclusions.",settle=1)
