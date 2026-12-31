"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2022-mirror-planet"

class MirrorPlanet2022(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["temperature_curve"]
        pl=Plot((0,55),(26,30),[10,20,30,40,50],[26,27,28,29,30],"envelope temperature (kelvin)","apparent magnitude (larger is fainter)",width=7.6,height=3.6,centre=(-1,.55))
        curve=pl.curve([r["temperature_k"] for r in rows],[r["magnitude"] for r in rows],P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"A mirror-matter planet might reflect light from an ordinary-matter envelope.")
        self.play(Create(curve),run_time=2.5)
        cap=layout.say(self,"The envelope model links its temperature to its size and reflected brightness.",cap)
        case=layout.label(f"{d['curve_mass_earth']:g} Earth masses; ordinary fraction {d['curve_ordinary_fraction']:g}",font_size=18,color=P.SUBTLE).move_to([0,2.85,0])
        self.play(FadeIn(case),run_time=1)
        box=paper.result_readout("bright edge of full scan",f"{d['bright_mag']:.2f} mag",P.GREEN).move_to([4.5,1,0])
        pub=layout.label(f"paper: {d['published']:.1f} mag",font_size=18,color=P.SUBTLE).next_to(box,DOWN,buff=.2)
        self.play(FadeIn(box),FadeIn(pub),run_time=1)
        cap=layout.say(self,"The full parameter scan roughly reproduces the paper's bright edge.",cap)
        cap=layout.say(self,"That conditional brightness is not evidence for mirror matter or a planet.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Bright edge: {d['bright_mag']:.2f} mag here; paper: {d['published']:.1f} mag.",settle=1)
