"""Zeebe (2026): passing stars that jolt Planet9's orbit, counted per set
against the paper's Table 2.

Data: anim.json -> papers -> p9-2026-orbit-disruption (four ensembles of 120
flyby sequences over 4.4 Gyr, every star with b < 2,500 AU integrated with
the giant planets; HD 7977 with its Gaia DR3 geometry).
"""
from manim import (DOWN, LEFT, UP, Create, Dot, FadeIn, FadeOut, GrowFromEdge, Indicate,
                   Line, Rectangle, Scene, VGroup)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-orbit-disruption"


class OrbitDisruption2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))

        # 1. every orbit-shifting encounter: impact parameter against the shift
        # an encounter that ejects Planet9 has no finite shift to plot
        enc = [e for e in d["encounters"] if e["delta_frac"] is not None]
        thr = d["threshold_frac"]
        top = max(e["delta_frac"] for e in enc)
        y_hi = 10 if top > 3 else 3
        pl = Plot((20, d["b_max_au"]), (thr, y_hi), [30, 100, 300, 1000, d["b_max_au"]],
                  [v for v in (0.1, 0.3, 1, 3, 10) if v <= y_hi],
                  "star's closest approach to the Sun (AU)", "orbit shift / initial size",
                  x_log=True, y_log=True, x_fmt="{:,.0f}", width=7.2, height=3.4,
                  centre=(-1.6, 0.6))
        colour = {"G01-500": P.TEAL}
        dots = VGroup(*[Dot(pl.p(e["b_au"], e["delta_frac"]), radius=0.045,
                            color=colour.get(e["set"], P.ORANGE)) for e in enc])
        scope = layout.label(
            f"{d['n_sequences']} runs of 4.4 Gyr per set; stars passing within "
            f"{d['b_max_au']:,.0f} AU integrated", font_size=18, color=P.SUBTLE).move_to([0, 2.85, 0])
        keys = VGroup(
            layout.label("orange: Planet9 at 700 AU", font_size=17, color=P.ORANGE),
            layout.label("teal: Planet9 at 500 AU", font_size=17, color=P.TEAL),
            layout.label(f"floor: shift of {thr:.0%}", font_size=17, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.15, aligned_edge=LEFT).move_to([4.6, 1.8, 0])
        self.play(FadeIn(pl), FadeIn(scope), run_time=1)
        cap = layout.say(self, f"Each dot is a passing star that shifted Planet9's orbit by over {thr:.0%}",
                         hold=False)
        self.play(FadeIn(dots, lag_ratio=0.02), FadeIn(keys), run_time=3)
        self.wait(1.5)
        cap = layout.say(self, "Closer stars do more damage, and a few redraw the orbit entirely", cap,
                         hold=False)
        self.play(*[Indicate(dot, scale_factor=1.6) for dot, e in zip(dots, enc)
                    if e["delta_frac"] > 1], run_time=1.5)
        self.wait(2.0)

        # 2. Table 2: such encounters per run, ours against the paper's
        sets = d["sets"]
        top_f = max(max(s["f"], s["published_f"]) for s in sets) * 1.15
        x0, width = -2.4, 6.0
        rows = VGroup()
        for j, s in enumerate(sets):
            y = 2.1 - 0.95 * j
            col = P.TEAL if s["a9_au"] < 600 else P.ORANGE
            name = layout.label(s["set"], font_size=18).next_to([x0, y, 0], LEFT, buff=0.25)
            bar = Rectangle(width=width * s["f"] / top_f, height=0.36, stroke_width=0)
            bar.set_fill(col, opacity=0.75).move_to([x0, y, 0], aligned_edge=LEFT)
            tick = Line([x0 + width * s["published_f"] / top_f, y - 0.3, 0],
                        [x0 + width * s["published_f"] / top_f, y + 0.3, 0],
                        color=P.FG, stroke_width=4)
            nums = layout.label(f"{s['f']:.2f} ({s['n_ce']} of {s['n_kept']}); paper {s['published_f']:.2f}",
                                font_size=17, color=P.SUBTLE)
            nums.next_to(bar, DOWN, buff=0.08).align_to(bar, LEFT)
            gap = layout.label(f"{s['sigma_low']:.1f}σ low", font_size=18,
                               color=P.RED if s["sigma_low"] > 2 else P.SUBTLE)
            gap.move_to([x0 + width + 0.9, y, 0])
            rows.add(VGroup(name, bar, tick, nums, gap))
        tick_key = layout.label("white tick: paper's Table 2", font_size=17,
                                color=P.SUBTLE).move_to([0.6, 2.85, 0])
        self.play(FadeOut(VGroup(pl, dots, keys, scope)), run_time=0.6)
        cap = layout.say(self, "Per run we count fewer jolts in every set; two sets miss well beyond the noise",
                         cap, hold=False)
        self.play(*[GrowFromEdge(r[1], LEFT) for r in rows],
                  *[FadeIn(VGroup(r[0], r[2], r[3])) for r in rows], FadeIn(tick_key), run_time=1.5)
        self.play(*[FadeIn(r[4], shift=LEFT * 0.2) for r in rows], run_time=0.8)
        far = [r for r, s in zip(rows, sets) if s["sigma_low"] > 2]
        self.play(*[Indicate(r[1], color=P.RED) for r in far], run_time=1.5)
        self.wait(2.0)
        cap = layout.say(self, "The paper does not say how the shift across an encounter is read", cap,
                         hold=False)
        self.play(*[Indicate(r[2], scale_factor=1.3) for r in rows], run_time=1.5)
        self.wait(2.0)

        # 3. HD 7977, the star that may have passed recently
        hd = d["hd7977"]
        aside = VGroup(
            layout.label(f"HD 7977, Gaia geometry: orbit size moves {hd['da_au']:.1f} AU",
                         font_size=18, color=P.PURPLE),
            layout.label(f"paper: a few AU (at most {hd['published_da_au_max']:g})",
                         font_size=17, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.12).move_to([0, -1.85, 0])
        cap = layout.say(self, "The recent close star HD 7977 barely moves the orbit, as the paper finds", cap,
                         hold=False)
        self.play(FadeIn(aside, shift=UP * 0.1), run_time=0.8)
        self.wait(3.5)
        self.play(FadeOut(cap), FadeOut(aside), run_time=0.4)
        layout.show_takeaway(
            self, f"Orbit-shifting encounters per run: {d['f_pooled']:.2f}; "
            f"paper: {d['published_f_pooled']:.2f} over the four sets.", settle=1)
