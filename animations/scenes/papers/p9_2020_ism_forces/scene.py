"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2020-ism-forces"

class IsmForces2020(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["force_curves"]
        pl=Plot((.0001,.01),(.000001,1000),[.0001,.001,.01],[.000001,.001,1,1000],"probe speed / speed of light","force / planet's gravity",width=7.3,height=3.7,centre=(-1.65,.55),x_log=True,y_log=True)
        drag=pl.curve([r["speed_c"] for r in rows],[r["drag_ratio"] for r in rows],P.ORANGE)
        magnetic=pl.curve([r["speed_c"] for r in rows],[r["magnetic_ratio"] for r in rows],P.PURPLE)
        equal=pl.hline(1,P.SUBTLE)
        key=VGroup(layout.label("gas drag",font_size=19,color=P.ORANGE),layout.label("magnetic force",font_size=19,color=P.PURPLE)).arrange(DOWN,buff=.25).move_to([4.3,2,0])
        case=layout.label(f"{d['probe_mass_g']:g} g probe; {d['planet_mass_earth']:g} Earth masses; miss distance {d['impact_au']:g} AU",font_size=18,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(FadeIn(pl),Create(equal),FadeIn(case),run_time=1)
        cap=layout.say(self,"A small probe feels interstellar gas and magnetic fields as well as gravity.")
        self.play(Create(drag),FadeIn(key[0]),run_time=2)
        cap=layout.say(self,"Gas drag rises rapidly with speed and can overwhelm the planet's pull.",cap)
        self.play(Create(magnetic),FadeIn(key[1]),run_time=2)
        cap=layout.say(self,"A charged probe also feels a magnetic force, adding another competing signal.",cap)
        box=paper.result_readout(f"mass for drag SNR {d['snr_threshold']:g}",f"{d['mass_g']/1000:.1f} kg",P.ORANGE).move_to([4.3,.2,0])
        pub=layout.label(f"paper: {d['published']/1000:.1f} kg",font_size=18,color=P.SUBTLE).next_to(box,DOWN,buff=.2)
        speed=layout.label(f"threshold at {d['speed_c']:g} c",font_size=18,color=P.SUBTLE).next_to(pub,DOWN,buff=.2)
        self.play(FadeIn(box),FadeIn(pub),FadeIn(speed),run_time=1)
        cap=layout.say(self,"The printed drag formula requires a heavier probe than the paper quotes.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Drag threshold: {d['mass_g']/1000:.1f} kg here; paper: {d['published']/1000:.1f} kg.",settle=1)
