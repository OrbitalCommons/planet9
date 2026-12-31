"""Archived new-core cluster-stage distribution against the DES sample."""
from manim import Scene, Create, FadeIn, FadeOut, Indicate, DOWN
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2023-radial-distribution"


class RadialDistribution2023(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        lo, hi = d["a_bounds_au"]
        pl = Plot((lo, hi), (0, 1), [lo, 100, 150, hi], [0, .25, .5, .75, 1],
                  "semimajor axis (AU)", "cumulative fraction", width=7.6,
                  height=3.6, centre=(-1.25, .55))
        def curve(key, colour):
            rows = d[key]
            return pl.curve([r["a_au"] for r in rows], [r["fraction"] for r in rows], colour)
        observed = curve("observed_cdf", P.GREEN)
        intrinsic = curve("intrinsic_cdf", P.ORANGE)
        biased = curve("model_cdf", P.BLUE)
        source = "Recomputed" if d["archived"]["rerun"] else "Archived new-core run"
        scope = layout.label(f"{source}: {d['n_initial']} bodies, {d['end_myr']:g} Myr",
                             font_size=19, color=P.SUBTLE).move_to([0, 2.85, 0])
        self.play(FadeIn(pl), FadeIn(scope), run_time=1)
        cap = layout.say(self, "A passing star can lift scattered objects beyond Neptune's reach.")
        self.play(Create(intrinsic), run_time=2)
        key1 = layout.label("orange: before survey selection", font_size=18, color=P.ORANGE).move_to([4.5, 2.0, 0])
        self.play(FadeIn(key1), run_time=.5)
        cap = layout.say(self, "The orange curve shows the detached bodies produced by the encounter.", cap)
        key2 = layout.label("blue: after survey selection", font_size=18, color=P.BLUE).move_to([4.5, 1.55, 0])
        self.play(Create(biased), FadeIn(key2), run_time=2)
        cap = layout.say(self, "Survey selection strongly changes the predicted radial distribution.", cap)
        key3 = layout.label(f"green: {d['n_observed']} DES objects", font_size=18, color=P.GREEN).move_to([4.5, 1.1, 0])
        self.play(Create(observed), FadeIn(key3), run_time=2)
        box = paper.result_readout("archived K–S probability", f"{d['ks_p']:.1%}", P.BLUE).move_to([4.5, .05, 0])
        pub = layout.label(f"paper: {d['published_ks_p']:.0%} at {d['published_end_gyr']:g} Gyr",
                           font_size=18, color=P.SUBTLE).next_to(box, DOWN, buff=.2)
        window = layout.label(f"{d['implanted_count']} implants; {d['confidence']:.0%} interval",
                              font_size=18, color=P.SUBTLE).next_to(pub, DOWN, buff=.2)
        ci = layout.label(
            f"{d['implanted_interval'][0]:.2%}–{d['implanted_interval'][1]:.2%}; paper: {d['published_implanted_fraction']:.2%}",
            font_size=16, color=P.SUBTLE).next_to(window, DOWN, buff=.18)
        self.play(FadeIn(box), FadeIn(pub), FadeIn(window), FadeIn(ci), run_time=1)
        cap = layout.say(self, "The paper's long evolution and survey simulator are not reproduced here.", cap)
        self.play(Indicate(biased, scale_factor=1.015), run_time=1)
        self.play(FadeOut(cap), run_time=.3)
        layout.show_takeaway(self, f"{d['implanted_count']} implants are a noisy count; the full survey comparison remains unfinished.", settle=1)
