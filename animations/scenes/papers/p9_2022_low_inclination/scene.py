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
        pl=Plot((0,d["period_myr"]*1.05),(0,8),[0,d["published"],d["period_myr"]],[0,2,4,6,8],"elapsed time (million years)","inclination to the ecliptic (degrees)",width=8.2,height=3.6,centre=(.4,.35),x_fmt="{:.0f}")
        curve=pl.curve([r["time_myr"] for r in rows],[r["inclination_deg"] for r in rows],P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"The giant planets slowly turn the pole of this distant, nearly flat orbit.")
        self.play(Create(curve),run_time=3)
        cap=layout.say(self,"An orbit-averaged model predicts a small tilt cycle, shown from its maximum phase.",cap)
        line=pl.vline(d["published"],P.PURPLE)
        label=layout.label(f"paper's N-body clock: about {d['published']:g} million years",font_size=19,color=P.PURPLE).move_to([0,2.85,0])
        self.play(Create(line),FadeIn(label),run_time=1)
        cap=layout.say(self,"That averaged clock is much slower than the paper's direct-integration estimate.",cap)
        note=layout.label(f"quadrupole clock: {d['period_myr']:.0f} million years",font_size=19,color=P.ORANGE).move_to([0,2.48,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"This geometry check does not rerun the long-term survival of orbital clones.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,"The low tilt is reproduced; the two clock estimates use different dynamics.",settle=1)
