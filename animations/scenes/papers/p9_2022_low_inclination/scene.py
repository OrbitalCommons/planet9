"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2022-low-inclination"

class LowInclination2022(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["precession_curve"]
        nb=d["nbody_period_myr"]
        pl=Plot((0,d["period_myr"]*1.05),(0,8),[0,d["published"],nb,d["period_myr"]],[0,2,4,6,8],"elapsed time (million years)","inclination to the ecliptic (degrees)",width=8.2,height=3.1,centre=(.4,.45),x_fmt="{:.0f}")
        nbody=pl.curve(d["nbody_time_myr"],d["nbody_inclination_deg"],P.FG,stroke_width=2.0)
        curve=pl.curve([r["time_myr"] for r in rows],[r["inclination_deg"] for r in rows],P.ORANGE)
        epoch_note=layout.label(d["initialization_note"] + f" {d['nbody_span_myr']:.0f} Myr run.",font_size=16,color=P.SUBTLE).move_to([0,-2.1,0])
        self.play(FadeIn(pl),FadeIn(epoch_note),run_time=1)
        cap=layout.say(self,"The giant planets slowly turn the pole of this distant, nearly flat orbit.")
        self.play(Create(nbody),run_time=3)
        cap=layout.say(self,f"The orbit's pole takes about {nb:.0f} million years to turn.",cap)
        ours=layout.label(f"direct integration: {nb:.0f} million years",font_size=19,color=P.FG).move_to([0,2.95,0])
        self.play(Create(pl.vline(nb,P.FG)),FadeIn(ours),run_time=1)
        line=pl.vline(d["published"],P.SUBTLE)
        label=layout.label(f"paper: about {d['published']:g} million years",font_size=19,color=P.SUBTLE).move_to([0,2.6,0])
        self.play(Create(line),FadeIn(label),run_time=1)
        cap=layout.say(self,f"The paper's {d['published_clone_count']:,} clones swing in about {d['published']:g} million years.",cap)
        self.play(Create(curve),run_time=2)
        note=layout.label(f"averaged quadrupole clock: {d['period_myr']:.0f} million years",font_size=19,color=P.ORANGE).move_to([0,2.25,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"An orbit-averaged model is slower still.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Similar tilt range; period {nb:.0f} million years, not the paper's {d['published']:g}.",settle=1)
