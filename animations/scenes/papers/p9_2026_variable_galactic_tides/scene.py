"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-variable-galactic-tides"

class VariableGalacticTides2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["curve"];times=[r["time_myr"] for r in rows]
        values=[[r["g_per_year2"][i]*1e15 for r in rows] for i in range(3)]
        low=min(min(v) for v in values);high=max(max(v) for v in values);pad=(high-low)*.1
        pl=Plot((min(times),max(times)),(low-pad,high+pad),[min(times),(min(times)+max(times))/2,max(times)],[low,0,high],"time (million years)","diagonal Galactic tide (10⁻¹⁵ / year²)",width=8.2,height=3.4,centre=(.4,.45),y_fmt="{:.1f}")
        curves=VGroup(*[pl.curve(times,v,c) for v,c in zip(values,[P.TEAL,P.ORANGE,P.PURPLE])])
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"The Sun's Galactic orbit carries it through a changing tidal environment.")
        self.play(Create(curves),run_time=3)
        run="recomputed fields" if d["archived"]["rerun"] else "archived fields"
        key=layout.label(f"{run}; teal G1, orange G2, purple G3",font_size=18,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(FadeIn(key),run_time=1)
        cap=layout.say(self,"These curves track different directions of the tide along the Sun's modelled orbit.",cap)
        note=layout.label(f"nominal variation: {d['variation']:.1f}×; paper's ensemble scale: about {d['published']:g}×",font_size=18,color=P.SUBTLE).move_to([0,2.48,0])
        self.play(FadeIn(note),run_time=1)
        cap=layout.say(self,"The paper's variation scale describes an ensemble, rather than this nominal orbit.",cap)
        cap=layout.say(self,"These changing tides are model outputs, not evidence of a distant planet.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,"Nominal-orbit variation is context; it is not scored against an ensemble-scale statement.",settle=1)
