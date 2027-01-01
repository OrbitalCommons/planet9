"""Bailey, Brown & Batygin (2018) -- can resonances locate Planet Nine?

Earlier work read Planet Nine's semimajor axis off the observed objects by
assuming each sits in a simple N/1 or N/2 resonance with it. Bailey et al.
simulate a scattered disk under eccentric Planet Nines and find most resonant
objects occupy high-order ratios instead; once every ratio is allowed, the
implied semimajor axis spreads into a plateau. The resonance forest, the
reduced-scale N-body census and both implied-a9 distributions shown here are the
crate's (anim.json -> papers -> p9-2018-resonance).
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    LaggedStart,
    Line,
    Scene,
    Transform,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, widgets

CRATE = "p9-2018-resonance"

A_LO, A_HI = 140.0, 610.0   # semimajor-axis window of the resonance strip (AU)
X_LO, X_HI = -6.1, 6.1      # its screen extent
STRIP_Y = -0.2              # strip baseline
NAMED = ((2, 1), (3, 1), (5, 2), (3, 2), (4, 1))  # simple ratios with room for a name


def sx(a):
    return X_LO + (a - A_LO) / (A_HI - A_LO) * (X_HI - X_LO)


def tick(a, h, color, width, opacity=1.0):
    return Line([sx(a), STRIP_Y, 0], [sx(a), STRIP_Y + h, 0], color=color,
                stroke_width=width).set_opacity(opacity)


class Resonance2018(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        a_p9 = d["a_p9"]
        n_kbo = len(d["kbo_axes"])
        full = [r for r in d["catalog_full"] if A_LO <= r["a_au"] <= A_HI]
        simple = [r for r in full if r["simple"]]
        other = [r for r in full if not r["simple"]]

        self.add(paper.scene_header(CRATE))

        # 1. the resonance forest: simple ratios are sparse, all ratios are everywhere
        base = Line([X_LO, STRIP_Y, 0], [X_HI, STRIP_Y, 0], color=P.MUTED, stroke_width=2)
        nums = VGroup(*[
            layout.label(f"{a}", font_size=17, color=P.FG).next_to([sx(a), STRIP_Y, 0], DOWN,
                                                                   buff=0.12)
            for a in range(200, 501, 100)
        ])
        a_lab = layout.label("average distance of an object from the Sun (AU)", font_size=17,
                             color=P.FG)
        a_lab.next_to(nums, DOWN, buff=0.15)
        p9 = Dot([sx(a_p9), STRIP_Y, 0], radius=0.1, color=P.BLUE).set_z_index(3)
        p9_lab = layout.label(f"Planet9\n{a_p9:.0f} AU", font_size=17, color=P.BLUE,
                              weight="BOLD")
        p9_lab.next_to(p9, DOWN, buff=0.15)
        self.play(Create(base), FadeIn(nums), FadeIn(a_lab), FadeIn(p9), FadeIn(p9_lab),
                  run_time=0.8)

        s_ticks = VGroup(*[tick(r["a_au"], 1.1, P.ORANGE, 3) for r in simple])
        s_names = VGroup(*[
            layout.label(f"{r['p']}:{r['q']}", font_size=17, color=P.ORANGE)
            .next_to([sx(r["a_au"]), STRIP_Y + 1.1, 0], UP, buff=0.08)
            for r in simple if (r["p"], r["q"]) in NAMED
        ])
        cap = layout.say(
            self, f"Earlier work assumed simple resonances, like 2:1 or 3:1. Here are "
            f"{len(simple)}.", hold=False)
        self.play(LaggedStart(*[Create(t) for t in s_ticks], lag_ratio=0.08), FadeIn(s_names),
                  run_time=2.0)
        self.wait(1.2)

        o_ticks = VGroup(*[tick(r["a_au"], 0.7, P.FG, 1.2, opacity=0.45) for r in other])
        cap = layout.say(
            self, f"The catalogue extends to p = {d['catalog_p_max']}, q = {d['catalog_q_max']}.",
            cap, hold=False)
        self.play(LaggedStart(*[Create(t) for t in o_ticks], lag_ratio=0.01), run_time=2.8)
        self.wait(1.0)

        # 2. which resonances simulated objects actually occupy
        res = sorted(d["resonant"], key=lambda r: r["a_res_au"])
        stack = {}
        pdots = VGroup()
        bins = [round(sx(r["a_res_au"]) / 0.18) for r in res]
        max_stack = max(bins.count(b) for b in set(bins))
        step = min(0.18, 1.25 / max(1, max_stack - 1))
        self.play(FadeOut(s_names), run_time=0.3)
        for r in res:
            col = P.ORANGE if r["simple"] else P.TEAL
            key = round(sx(r["a_res_au"]) / 0.18)
            level = stack.get(key, 0)
            stack[key] = level + 1
            pdots.add(Dot([key * 0.18, 1.1 + step * level, 0], radius=min(0.065, step * 0.42),
                          color=col))
        n_res, n_s, n_tot = d["n_resonant"], d["n_simple"], d["n_total"]
        legend = VGroup(
            layout.label(f"in a simple ratio (N:1 or N:2): {n_s}", font_size=17, color=P.ORANGE),
            layout.label(f"in some other ratio: {n_res - n_s}", font_size=17, color=P.TEAL),
        ).arrange(RIGHT, buff=0.7)
        legend.move_to([0, 2.7, 0])
        cap = layout.say(
            self, f"Our short run tags {n_res} of {n_tot} objects as resonant.",
            cap, hold=False)
        self.play(LaggedStart(*[FadeIn(p, shift=DOWN * 0.3) for p in pdots], lag_ratio=0.06),
                  run_time=2.4)
        self.play(FadeIn(legend), run_time=0.6)
        self.wait(1.2)

        odds = paper.result_readout(
            f"chance all {layout.count_word(n_kbo)} sit in simple ratios "
            "(95% upper limit, worst-case Planet9 eccentricity)",
            f"at most 1 in {round(1.0 / d['p_all6_upper95_max_e9']):,.0f}",
            color=P.ORANGE).scale(0.8)
        odds[1][0].set_color(P.FG)
        odds.move_to([0, -1.45, 0])
        n_census = d["census"][0]["n_particles"]
        note = layout.label(
            f"from {n_census} objects per eccentricity over {d['t_kyr']:.0f} thousand years; "
            f"paper: {d['published_run_gyr']:.0f} billion\n"
            f"paper bound: below {100 * d['published_p_all6_upper_bound']:.0f}%, "
            f"1 in {1.0 / d['published_p_all6_upper_bound']:.0f}", font_size=16,
                            color=P.FG)
        note.next_to(odds, DOWN, buff=0.14)
        cap = layout.say(
            self, f"Only {n_s} of those {n_res} sit in a simple ratio. "
            f"{layout.count_word(n_kbo, capital=True)} in a row is a long shot.", cap, hold=False)
        self.play(FadeOut(a_lab), FadeOut(p9_lab), FadeOut(nums), run_time=0.3)
        self.play(FadeIn(odds, shift=UP * 0.1), FadeIn(note), run_time=0.7)
        self.wait(2.8)
        stage = VGroup(base, p9, s_ticks, s_names, o_ticks, pdots, legend, odds, note)
        self.play(FadeOut(stage), FadeOut(cap), run_time=0.5)

        # 3. what that does to the semimajor axis inferred from the six objects
        a9 = np.array(d["a9_dist"]["a9_au"])
        f5 = np.array(d["a9_dist"]["f5"]) * 1e3
        fu = np.array(d["a9_dist"]["full"]) * 1e3
        top = float(np.ceil(f5.max() * 1.25))
        ax, labels = widgets.labeled_axes(
            [300, 1000, 100], [0, top, top / 4],
            x_label="Planet9's average distance from the Sun (AU)",
            numbers=False, x_length=10.0, y_length=4.0, shift_down=-0.35)
        ax.get_x_axis().add_numbers(range(300, 1001, 100), font_size=22)
        labels[0].shift(DOWN * 0.3)
        labels.add(layout.label(f"how well it fits the {layout.count_word(n_kbo)} orbits",
                                font_size=17, color=P.FG)
                   .rotate(np.pi / 2).next_to(ax, LEFT, buff=0.15))
        c_f5 = widgets.curve(ax, a9, f5, color=P.ORANGE)
        c_fu = widgets.curve(ax, a9, fu, color=P.TEAL)
        peak = widgets.marker_line(ax, d["f5_peak_a9"], (0, top),
                                   f"best fit: {d['f5_peak_a9']:.0f} AU",
                                   color=P.ORANGE, font_size=16, side=RIGHT)
        self.play(Create(ax), FadeIn(labels), run_time=0.6)
        cap = layout.say(self, "Allow only the simplest ratios and the "
                         f"{layout.count_word(n_kbo)} orbits pick one distance.", hold=False)
        self.play(Create(c_f5), run_time=2.2)
        self.play(Create(peak), run_time=0.8)
        self.wait(1.0)

        ghost = c_f5.copy().set_stroke(opacity=0.35)
        self.add(ghost)
        cap = layout.say(self, "Allow higher-order ratios and the preferred distance spreads out.",
                         cap, hold=False)
        self.play(Transform(c_f5, c_fu), run_time=2.4)
        ratios = VGroup(
            layout.label(f"simplest ratios: peak {d['f5_peak_to_mean']:.1f}× the average",
                         font_size=17, color=P.ORANGE),
            layout.label(f"every ratio: peak {d['full_peak_to_mean']:.1f}× the average",
                         font_size=17, color=P.TEAL),
        ).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
        ratios.move_to(ax.c2p(850, 0.84 * top))
        self.play(FadeIn(ratios), run_time=0.6)
        self.wait(2.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Resonances are too densely packed to tell us where Planet9 is.",
            settle=1.0)
