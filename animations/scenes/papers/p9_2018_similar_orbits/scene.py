"""Real covariance input and explicit control-population sensitivity."""
from manim import Scene, VGroup, Dot, Line, Create, FadeIn, FadeOut, Indicate, UP, DOWN
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot
CRATE = "p9-2018-similar-orbits"


class SimilarOrbits2018(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows = d["orbits"]
        pl = Plot((0, 350), (-.5, 2.5), [0, 100, 200, 300], [],
                  "distance from Sun (AU)", "", width=8, height=3.4, centre=(1, .55))
        names = VGroup(*[layout.label(r["name"], font_size=18).move_to([-4.7, pl.p(0, 2-i)[1], 0])
                         for i, r in enumerate(rows)])
        spans = VGroup(*[Line(pl.p(r["q_au"], 2-i), pl.p(r["aphelion_au"], 2-i),
                             stroke_width=6, color=P.GREEN) for i, r in enumerate(rows)])
        self.play(FadeIn(pl), FadeIn(names), run_time=.7)
        self.play(Create(spans), run_time=2)
        cap = layout.say(self, "These observed orbits reach similar nearest and farthest distances from the Sun.")
        cap = layout.say(self, "Random comparison groups ask whether that resemblance is unusual.", cap)
        row = d["metrics"][0]
        values = [row["fraction"], row["later_fraction"], row["selected_fraction"]]
        upper = max(values + [row["published"]]) * 1.2
        ax = Plot((0, upper), (-.5, 2.5), [0, upper/2, upper], [],
                  "fraction of random triplets at least as similar", "", width=8,
                  height=3.4, centre=(1, .55), x_fmt=lambda v: f"{100*v:.2f}%")
        colors = [P.ORANGE, P.BLUE, P.PURPLE]
        titles = ["uniform control", "later QV89 covariance", "selection variant"]
        heads = VGroup(*[layout.label(t, font_size=17, color=c).move_to([-4.7, ax.p(0, 2-i)[1], 0])
                         for i, (t, c) in enumerate(zip(titles, colors))])
        points = VGroup(*[Dot(ax.p(v, 2-i), radius=.085, color=c)
                          for i, (v, c) in enumerate(zip(values, colors))])
        ref = Line(ax.p(row["published"], -.3), ax.p(row["published"], 2.3), color=P.GREEN)
        ref_label = layout.label(f"paper: {100*row['published']:.4f}%", font_size=18, color=P.GREEN)
        ref_label.next_to(ref, UP, buff=.12)
        self.play(FadeOut(VGroup(pl, names, spans)), run_time=.5)
        self.play(FadeIn(ax), FadeIn(heads), Create(ref), FadeIn(ref_label), run_time=.8)
        self.play(FadeIn(points), run_time=1)
        cap = layout.say(self, f"Only {d['audit']['available_covariances']} of {d['audit']['triplet_members']} objects has a public covariance in this later catalogue.", cap)
        self.play(Indicate(points[1]), run_time=.7)
        cap = layout.say(self, "That replacement barely changes how often random triplets look as similar.", cap)
        self.play(Indicate(points[2]), run_time=.7)
        cap = layout.say(self, "Applying the cited survey selection shifts the answer in the other direction.", cap)
        cap = layout.say(self, "Neither variant reproduces the paper's probability.", cap)
        self.play(FadeOut(cap), run_time=.3)
        layout.show_takeaway(self, "The mismatch remains, and missing correlations alone do not explain it.")
