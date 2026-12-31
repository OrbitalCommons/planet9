"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2020-brute-force"

class BruteForce2020(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["curve"]
        pl=Plot((0,10),(0,1.1),[0,2,4,6,8,10],[0,.25,.5,.75,1],"elapsed time / encounter timescale","fraction of final deflection",width=7.3,height=3.7,centre=(-1.65,.55),y_fmt=lambda v:f"{v:.0%}")
        curve=pl.curve([r["time_over_t"] for r in rows],[r["fraction"] for r in rows],P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"A fast probe bends slightly as it passes the gravity of a distant planet.")
        self.play(Create(curve),run_time=3)
        cap=layout.say(self,"The angular signal grows gradually and approaches a final deflection.",cap)
        box=paper.result_readout("final deflection",f"{d['angle_rad']:.2e} rad",P.ORANGE).move_to([4.3,1.2,0])
        pub=layout.label(f"paper: {d['published']:.1e} rad",font_size=18,color=P.SUBTLE).next_to(box,DOWN,buff=.2)
        self.play(FadeIn(box),FadeIn(pub),run_time=1)
        cap=layout.say(self,"The calculated deflection agrees at the paper's printed angular precision.",cap)
        case=layout.label(f"{d['mass_earth']:g} Earth masses\nmiss distance {d['impact_au']:g} AU\nspeed {d['speed_c']:g} c",font_size=18,color=P.SUBTLE).move_to([4.3,-1.1,0])
        self.play(FadeIn(case),run_time=1)
        cap=layout.say(self,"Recovering the tiny signal still needs precise tracking and control of other forces.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Deflection: {d['angle_rad']:.2e} rad here; paper: {d['published']:.1e} rad.",settle=1)
