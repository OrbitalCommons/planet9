"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2023-dark-satellites"

class DarkSatellites2023(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["spectrum"]
        pl=Plot((0,310),(1e-10,1e-5),[0,100,200,300],[1e-10,1e-8,1e-6,1e-5],"frequency (GHz)","satellite flux (Jy)",width=8.2,height=3.7,centre=(.4,.35),y_log=True,y_fmt="{:.0e}")
        curve=pl.curve([r["frequency_ghz"] for r in rows],[r["flux_jy"] for r in rows],P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"A tidally heated satellite could shine even if its hypothetical primary were dark.")
        self.play(Create(curve),run_time=2.5)
        cap=layout.say(self,"This conditional satellite model predicts a rising millimetre spectrum.",cap)
        limit=pl.hline(d["published_alma_limit_jy"],P.PURPLE)
        label=layout.label("paper's ALMA sensitivity",font_size=19,color=P.PURPLE).move_to([-1,2.85,0])
        self.play(Create(limit),FadeIn(label),run_time=1)
        cap=layout.say(self,"Part of that spectrum rises above the sensitivity quoted in the paper.",cap)
        note=layout.label(f"computed endpoint: {d['flux_jy']:.2e} Jy; paper: {d['published']:.1e}",font_size=18,color=P.SUBTLE).move_to([0,2.48,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"The endpoint flux reproduces, but this is neither a satellite detection nor a sky search.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Satellite flux: {d['flux_jy']:.2e} Jy; paper: {d['published']:.1e} Jy.",settle=1)
