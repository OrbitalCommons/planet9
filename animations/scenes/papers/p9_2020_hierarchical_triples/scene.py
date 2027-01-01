"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2020-hierarchical-triples"

class HierarchicalTriples2020(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows=d["eccentricity_curve"]
        pl=Plot((.08,.52),(.74,.84),[.1,.2,.3,.4,.5],[.74,.76,.78,.8,.82,.84],"inner / outer orbit size","maximum eccentricity",width=8.2,height=3.7,centre=(.4,.55),y_fmt="{:.2f}")
        curve=pl.curve([r["alpha"] for r in rows],[r["emax"] for r in rows],P.ORANGE)
        self.play(FadeIn(pl),run_time=1)
        cap=layout.say(self,"A tilted inner orbit can become more elongated under an outer companion's pull.")
        self.play(Create(curve),run_time=2.5)
        cap=layout.say(self,"Averaging the gravity over both orbits gives this maximum eccentricity.",cap)
        points=VGroup(*[Dot(pl.p(r["alpha"],r["published"]),radius=.065,color=P.PURPLE) for r in rows])
        key=layout.label(f"paper's curve points; initial tilt {d['reference_inclination_deg']:g}°",font_size=19,color=P.PURPLE).move_to([0,2.85,0])
        self.play(FadeIn(points),FadeIn(key),run_time=1.5)
        cap=layout.say(self,"The computed values closely follow the paper's orbit-averaged curve.",cap)
        self.play(Indicate(points[-1]),run_time=1)
        cap=layout.say(self,"The resonance threshold from direct integrations is a separate, untested result.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"Maximum eccentricity: {d['emax']:.4f} here; paper: {d['published']:.3f}.",settle=1)
