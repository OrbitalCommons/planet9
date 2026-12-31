"""Dahlen, Edelman & Martin (2026): how often a passing field star ejects
Planet9, from the population the paper states.

Data: anim.json -> papers -> p9-2026-flyby-survival (a 20,000-flyby sample of
the stated population; Fig. 3 in 100 AU bins; ejection rates and shares with
their counting errors). The 1 solar-mass cap is shown only as a labelled
inference, never as the result.
"""
from manim import (DOWN, LEFT, RIGHT, UP, Create, Dot, FadeIn, FadeOut, GrowFromEdge,
                   Indicate, Line, Rectangle, Scene, VGroup)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-flyby-survival"


def pct(x, digits=2):
    return f"{100 * x:.{digits}f}%"


class FlybySurvival2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))

        # 1. Fig. 3: ejection chance against the star's closest approach to Planet9
        fig = [r for r in d["fig3"] if r["ejected_pct"] > 0]
        pl = Plot((0, 1000), (0.05, 20), [0, 250, 500, 750, 1000], [0.1, 1, 10],
                  "star's closest approach to Planet9 (AU)", "flybys that eject it (%)",
                  y_log=True, width=7.2, height=3.4, centre=(-1.6, 0.6))
        ours = pl.curve([r["d_au"] for r in fig], [r["ejected_pct"] for r in fig], P.ORANGE)
        theirs = VGroup(*[Dot(pl.p(r["d_au"], r["ejected_pct"]), radius=0.07, color=P.FG)
                          for r in d["fig3_published"]])
        pop = d["population"]
        scope = layout.label(
            f"{d['n_flybys']:,} of the paper's {d['paper_n_flybys']:,} flybys; stars "
            f"{pop['m_min']:g}–{pop['m_max']:g} solar masses, σ = {pop['sigma_kms']:g} km/s",
            font_size=18, color=P.SUBTLE).move_to([0, 2.85, 0])
        keys = VGroup(
            layout.label("orange: our flybys", font_size=17, color=P.ORANGE),
            layout.label("dots: paper's Fig. 3", font_size=17, color=P.FG),
        ).arrange(DOWN, buff=0.15, aligned_edge=LEFT).move_to([4.5, 1.9, 0])
        self.play(FadeIn(pl), FadeIn(scope), run_time=1)
        cap = layout.say(self, "Fly random stars past the Sun and count how often Planet9 is thrown out",
                         hold=False)
        self.play(Create(ours), FadeIn(keys[0]), run_time=3)
        self.wait(1.5)
        self.play(FadeIn(theirs), FadeIn(keys[1]), run_time=1)
        cap = layout.say(self, "Our curve runs well above the paper's at every distance", cap)
        self.play(Indicate(theirs, color=P.FG), run_time=1)

        # 2. the rates, ours with counting error against the paper's
        rates = d["rates"]
        top = max(max(r["ours"] + r["sigma"], r["published"]) for r in rates) * 1.15
        x0, width, row_h = -2.6, 6.0, 1.15
        bars = VGroup()
        for j, r in enumerate(rates):
            y = 2.0 - row_h * j
            name = layout.label(r["label"], font_size=18).next_to([x0, y, 0], LEFT, buff=0.25)
            bar = Rectangle(width=width * r["ours"] / top, height=0.38, stroke_width=0)
            bar.set_fill(P.ORANGE, opacity=0.75).move_to([x0, y, 0], aligned_edge=LEFT)
            err = Line([x0 + width * (r["ours"] - r["sigma"]) / top, y, 0],
                       [x0 + width * (r["ours"] + r["sigma"]) / top, y, 0],
                       color=P.FG, stroke_width=2)
            tick = Line([x0 + width * r["published"] / top, y - 0.32, 0],
                        [x0 + width * r["published"] / top, y + 0.32, 0],
                        color=P.FG, stroke_width=4)
            nums = layout.label(f"{pct(r['ours'])} ± {pct(r['sigma'])}; paper {pct(r['published'])}",
                                font_size=17, color=P.SUBTLE).next_to([x0, y - 0.25, 0], DOWN,
                                                                        buff=0.08, aligned_edge=LEFT)
            nums.align_to(bar, LEFT)
            ratio = layout.label(f"{r['ratio']:.1f}×", font_size=22, color=P.RED,
                                 weight="BOLD").move_to([x0 + width + 0.7, y, 0])
            bars.add(VGroup(name, bar, err, tick, nums, ratio))
        tick_key = layout.label("white tick: the paper's rate", font_size=17,
                                color=P.SUBTLE).move_to([0.5, 2.85, 0])
        self.play(FadeOut(VGroup(pl, ours, theirs, keys, scope)), run_time=0.6)
        cap = layout.say(self, "Per flyby inside 1000 AU, the stated stars eject Planet9 far too often",
                         cap, hold=False)
        self.play(*[GrowFromEdge(b[1], LEFT) for b in bars],
                  *[FadeIn(VGroup(b[0], b[2], b[3], b[4])) for b in bars], FadeIn(tick_key),
                  run_time=1.5)
        self.play(*[FadeIn(b[5], shift=LEFT * 0.2) for b in bars], run_time=0.8)
        self.wait(2.5)
        cap = layout.say(self, "Even the share of stars passing close enough misses, so the stars are the cause",
                         cap, hold=False)
        self.play(Indicate(bars[-1], scale_factor=1.03, color=P.RED), run_time=1.5)
        self.wait(2.5)

        # 3. the inference the numbers suggest, labelled as such; not run here
        aside = VGroup(
            layout.label(d["inferred_capped"]["label"], font_size=18, color=P.TEAL),
            layout.label("the crate's separate run of it; not the paper's stated stars",
                         font_size=17, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.12).move_to([0, -1.75, 0])
        cap = layout.say(self, "A mass cut near one Sun would come closer, but the paper does not say so",
                         cap, hold=False)
        self.play(FadeIn(aside, shift=UP * 0.1), run_time=0.8)
        self.play(*[Indicate(b[3], scale_factor=1.2) for b in bars], run_time=1.5)
        self.wait(2.0)
        self.play(FadeOut(cap), FadeOut(aside), run_time=0.4)
        layout.show_takeaway(
            self, f"Ejections per flyby: {pct(d['ejection_rate'])}; paper: "
            f"{pct(d['published_ejection_rate'])}, {d['ejection_ratio']:.1f} times fewer.", settle=1)
