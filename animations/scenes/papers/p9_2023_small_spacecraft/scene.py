"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2023-small-spacecraft"

class SmallSpacecraft2023(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["curve"]
        pl=Plot((10,70),(3e-10,1e-6),[15,30,45,60],[1e-9,1e-8,1e-7,1e-6],"probe speed (AU/year)","gravitational deflection (radians)",width=8.2,height=3.7,centre=(.4,.35),y_log=True,y_fmt="{:.0e}")
        curve=pl.curve([r["speed_au_year"] for r in rows],[r["angle_rad"] for r in rows],P.ORANGE)
        case=layout.label(f"{d['planet_mass_earth']:g} Earth masses; impact parameter {d['impact_au']:g} AU",font_size=18,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(FadeIn(pl),FadeIn(case),run_time=1)
        cap=layout.say(self,"A slower flyby gives a distant planet longer to bend a probe's path.")
        self.play(Create(curve),run_time=2.5)
        cap=layout.say(self,"The calculated angular deflection falls rapidly as probe speed rises.",cap)
        line=pl.hline(d["threshold_rad"],P.PURPLE)
        key=layout.label("paper's angular threshold",font_size=19,color=P.PURPLE).move_to([0,2.48,0])
        self.play(Create(line),FadeIn(key),run_time=1)
        cap=layout.say(self,"Tracking noise and nongravitational forces compete with that signal.",cap)
        note=layout.label(f"at {d['reference_speed_au_year']:.1f} AU/year: {d['deflection_rad']:.2e} rad; paper: {d['published']:.1e}",font_size=18,color=P.SUBTLE).move_to([1.4,1.75,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"The reference signal roughly matches; a full mission design remains untested.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Reference deflection: {d['deflection_rad']:.2e} rad; paper: {d['published']:.1e} rad.",settle=1)
