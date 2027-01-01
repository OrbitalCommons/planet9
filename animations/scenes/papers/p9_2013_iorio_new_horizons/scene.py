"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2013-iorio-new-horizons"

class IorioNewHorizons2013(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        case = layout.label(f"model: {d['mass_earth']:g} Earth masses at {d['distance_au']:g} AU", font_size=18, color=P.SUBTLE).move_to([-.8,2.85,0])
        self.add(case)
        t = d["time_years"]
        low = min(min(d["pinned_range_m"]),min(d["free_range_m"]))
        high = max(max(d["pinned_range_m"]),max(d["free_range_m"]))
        span = high-low
        pl = Plot((min(t),max(t)),(low-.1*span,high+.1*span),[min(t),max(t)], [low,low/2,0],
                  "elapsed years", "range change (m)",width=7.3,height=3.7,centre=(-1.6,.55),y_fmt="{:.1f}")
        pinned = pl.curve(t,d["pinned_range_m"],P.PURPLE)
        free = pl.curve(t,d["free_range_m"],P.ORANGE)
        key = VGroup(layout.label("Sun held fixed",font_size=19,color=P.PURPLE),layout.label("Sun also accelerates",font_size=19,color=P.ORANGE)).arrange(DOWN,buff=.25).move_to([4.3,2,0])
        self.play(FadeIn(pl),FadeIn(key[0]),run_time=1)
        cap = layout.say(self,"A distant planet could change the radio distance to New Horizons.")
        self.play(Create(pinned),run_time=2)
        cap = layout.say(self,"Holding the Sun fixed produces a much larger signal in this reconstruction.",cap)
        self.play(Create(free),FadeIn(key[1]),run_time=2)
        cap = layout.say(self,"Letting the Sun accelerate with the spacecraft cancels most of that signal.",cap)
        box = paper.result_readout("fixed-Sun range span",f"{d['pinned_amplitude_m']:.1f} m",P.PURPLE).move_to([4.3,.3,0])
        pub = layout.label(f"paper: about {d['published']:.0f} m",font_size=18,color=P.SUBTLE).next_to(box,DOWN,buff=.2)
        ctx = layout.label(f"Sun also falling: {d['free_amplitude_m']:.2f} m",font_size=18,color=P.ORANGE).next_to(pub,DOWN,buff=.2)
        self.play(FadeIn(box),FadeIn(pub),FadeIn(ctx),run_time=1)
        note = layout.label("Fixed-Sun interpretation is inferred",font_size=17,color=P.SUBTLE).move_to([4.3,-1.9,0])
        self.play(FadeIn(note),run_time=.8)
        cap = layout.say(self,"The paper does not state that the Sun was held fixed.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Sun fixed: {d['pinned_amplitude_m']:.1f} m, as the paper's about {d['published']:.0f} m; Sun falling: {d['free_amplitude_m']:.2f} m.",settle=1)
