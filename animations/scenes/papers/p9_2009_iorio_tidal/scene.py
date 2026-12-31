"""Computed results and explicit published comparisons; see the paper export."""
from manim import (Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN, LEFT, RIGHT)
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2009-iorio-tidal"

class IorioTidal2009(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        earth = d["masses"][1]
        pl = Plot((0, 360), (0, 250), [0, 90, 180, 270, 360], [0, 50, 100, 150, 200, 250],
                  "direction around the orbital plane (degrees)", "minimum distance (AU)",
                  width=7.3, height=3.7, centre=(-1.65, 0.55))
        curve = pl.curve(d["longitude_deg"], earth["ecliptic_au"], P.ORANGE)
        key = layout.label(earth["mass_label"] + "-mass candidate in the orbital plane", font_size=18, color=P.ORANGE).move_to([-1.5, 2.85, 0])
        self.play(FadeIn(pl), FadeIn(key), run_time=1)
        cap = layout.say(self, "A distant body's pull would slowly turn Mars's orbit.")
        self.play(Create(curve), run_time=3)
        cap = layout.say(self, "The distance bound changes as we look around the orbital plane.", cap)
        minimum = min(earth["ecliptic_au"])
        at = earth["ecliptic_au"].index(minimum)
        point = Dot(pl.p(d["longitude_deg"][at], minimum), color=P.TEAL, radius=.075)
        self.play(FadeIn(point), run_time=.5)
        self.play(Indicate(point), run_time=1)
        cap = layout.say(self, "Some directions hide a closer body because its turning effect is weaker.", cap)
        box = paper.result_readout("above the plane", f"{d['polar_earth_au']:.1f} AU", P.ORANGE).move_to([4.45, 1.25, 0])
        pub = layout.label(f"paper: {d['published']:.0f} AU", font_size=19, color=P.SUBTLE).next_to(box, DOWN, buff=.25)
        self.play(FadeIn(box), FadeIn(pub), run_time=1)
        cap = layout.say(self, "Looking above the plane gives a different bound, which misses the paper's value.", cap)
        self.play(FadeOut(cap), run_time=.3)
        layout.show_takeaway(self, f"Polar bound: {d['polar_earth_au']:.1f} AU here; paper: {d['published']:.0f} AU.", settle=1)
