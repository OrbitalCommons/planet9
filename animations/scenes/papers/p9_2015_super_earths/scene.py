"""Early coagulation growth, with the paper's milestones shown as comparisons."""
from manim import Scene, VGroup, Dot, Create, FadeIn, FadeOut, Indicate, DOWN
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2015-super-earths"


class SuperEarths2015(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows = d["growth"]
        pl = Plot((0, d["run_end_myr"]), (1e-5, 1e3),
                  [0, 20, 40, d["run_end_myr"]], [1e-5, 1e-3, .1, 10, 1e3],
                  "time (million years)", "largest radius (km)",
                  y_log=True, y_fmt="{:.0e}", width=7.6, height=3.6, centre=(-1.25, .55))
        curve = pl.curve([r["time_myr"] for r in rows],
                         [r["radius_km"] for r in rows], P.BLUE)
        run_label = "Recomputed" if d["archived"]["rerun"] else "Archived"
        scope = layout.label(f"{run_label} ring at {d['ring_au']:g} AU; paper mass bins",
                             font_size=19, color=P.SUBTLE).move_to([0, 2.85, 0])
        self.play(FadeIn(pl), FadeIn(scope), run_time=1)
        cap = layout.say(self, "Collisions grow icy bodies, while fragmentation and damping reshape the swarm.")
        self.play(Create(curve), run_time=3)
        cap = layout.say(self, "This reduced calculation follows the early growth of the largest body.", cap)
        points = VGroup(*[Dot(pl.p(r["published_time_myr"], r["radius_km"]),
                             radius=.065, color=P.ORANGE) for r in d["milestones"]])
        key = layout.label("orange: paper milestones", font_size=18, color=P.ORANGE).move_to([4.55, 2.1, 0])
        self.play(FadeIn(points), FadeIn(key), run_time=1)
        cap = layout.say(self, "The paper's milestones expose a delayed start followed by rapid growth.", cap)
        box = paper.result_readout(f"to {d['radius_target_km']:g} km radius",
                                   f"{d['time_1km_myr']:.1f} Myr", P.BLUE).move_to([4.55, .65, 0])
        pub = layout.label(f"paper: {d['published_time_1km_myr']:g} Myr",
                           font_size=20, color=P.ORANGE).next_to(box, DOWN, buff=.25)
        self.play(FadeIn(box), FadeIn(pub), run_time=1)
        cap = layout.say(self, "Matching the paper’s mass bins still leaves a large growth-time discrepancy.", cap)
        self.play(Indicate(box, scale_factor=1.04), run_time=1)
        cap = layout.say(self, "This early growth calculation does not establish successful super-Earth formation.", cap)
        self.play(FadeOut(cap), run_time=.3)
        layout.show_takeaway(self, f"Kilometre-sized bodies arrive {d['time_ratio']:.1f} times later than in the paper.", settle=1)
