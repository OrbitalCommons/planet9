"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2022-solar-barycentre"

class SolarBarycentre2022(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        t=d["time_years"]
        y0=d["without_planet_mean_subtracted_solar_radii"];y1=d["with_planet_mean_subtracted_solar_radii"]
        extent=max(max(map(abs,y0)),max(map(abs,y1)))*1.1
        pl=Plot((t[0],t[-1]),(-extent,extent),[1600,1700,1800,1900,2000],[-1,0,1],"calendar year","mean-subtracted distance (solar radii)",width=8.5,height=3.6,centre=(.4,.3))
        without=pl.curve(t,y0,P.SUBTLE);withplanet=pl.curve(t,y1,P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"The Sun moves around the Solar System's centre of mass as planets orbit.")
        self.play(Create(without),run_time=2)
        key=layout.label("grey: known planets; orange: proposed extra planet",font_size=18,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(Create(withplanet),FadeIn(key),run_time=2)
        cap=layout.say(self,"Adding the proposed planet changes the dominant rhythm in this scalar distance.",cap)
        note=layout.label(f"without: {d['without_period_years']:.1f} years; with: {d['period_years']:.1f} years",font_size=19,color=P.ORANGE).move_to([0,2.48,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"The two periods are close to the paper's estimates for the same quantity.",cap)
        cap=layout.say(self,"A rhythm in distance is not a forcing mechanism for the Sun's activity cycle.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"With the planet: {d['period_years']:.2f} years here; paper: {d['published']:.1f} years.",settle=1)
