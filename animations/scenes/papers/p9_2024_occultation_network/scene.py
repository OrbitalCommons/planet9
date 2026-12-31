"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2024-occultation-network"

class OccultationNetwork2024(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        values=d["mass_uncertainties_earth"]
        pl=Plot((0,1),(.1,max(values)*1.1),[0,.25,.5,.75,1],[.1,.2,.5,1,2],"fraction of sky at or below uncertainty",f"mass uncertainty at {d['reference_distance_au']:g} AU (Earth masses)",width=8.2,height=3.6,centre=(.4,.35),x_fmt=lambda v:f"{v:.0%}",y_log=True)
        curve=pl.curve([r["sky_fraction"] for r in d["sky_cdf"]],[r["mass_sigma_earth"] for r in d["sky_cdf"]],P.TEAL)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"A telescope network could track small bodies through their brief occultations of stars.")
        self.play(Create(curve),run_time=2.5)
        cap=layout.say(self,"The synthetic survey turns those tracks into a direction-dependent mass uncertainty.",cap)
        level=pl.hline(d["published"],P.PURPLE)
        label=layout.label(f"paper’s mass uncertainty at sky percentile {100*d['mass_percentile']:g}",font_size=18,color=P.PURPLE).move_to([0,2.85,0])
        self.play(Create(level),FadeIn(label),run_time=1)
        cap=layout.say(self,"The adopted Kuiper-belt floor is included before summarizing that sky coverage.",cap)
        note=layout.label(f"sky percentile {100*d['mass_percentile']:g}: {d['mass_sigma_p90']:.3f} here; paper: {d['published']:.3f}",font_size=18,color=P.SUBTLE).move_to([0,2.48,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"The lower event rate leaves a weaker mass constraint than the paper forecasts.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Mass uncertainty: {d['mass_sigma_p90']:.3f}; paper: {d['published']:.3f} Earth masses.",settle=1)
