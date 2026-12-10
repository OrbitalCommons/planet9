"""Geringer-Sameth, Golovich & Iwabuchi (2025) -- multi-year stacking searches
for solar system bodies.

Digital tracking: add every image of a field along a trial orbit, so a body too
faint for any one exposure adds up. The paper's contribution is the metric that
says how finely the trial orbits must be spaced, hence how many are needed, and
what the search then reaches. The crate computes the stacking gain, the signal
lost to a mismatched orbit, the trial count and its look-elsewhere cost, and
the share of the predicted Planet Nines a ZTF stack would newly reach.
Everything is from anim.json -> papers -> p9-2025-stacking.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    UP,
    Create,
    DashedVMobject,
    Dot,
    FadeIn,
    FadeOut,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, widgets
from p9_manim.plot import Plot

CRATE = "p9-2025-stacking"
CENTRE = (-1.9, 0.5)

SUPERSCRIPT = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")


def rows(items, font_size=17, buff=0.1):
    g = VGroup(*[layout.label(t, font_size=font_size, color=c) for t, c in items])
    return g.arrange(DOWN, buff=buff, aligned_edge=LEFT)


def power_label(v):
    k = int(round(np.log10(v)))
    return {0: "1", 1: "10", 2: "100", 3: "1,000"}.get(k, "10" + str(k).translate(SUPERSCRIPT))


class Stacking2025(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pub = d["published"]
        mm = d["mismatch"]
        p9 = d["p9"]

        self.add(paper.scene_header(CRATE))

        # 1. depth bought by stacking
        single, rubin = d["single_depth"], d["rubin_single_depth"]
        n_stack = d["stack_frames"]
        # the export samples fractional image counts; keep one point per whole count
        whole = np.round(np.array(d["depth"]["frames"]))
        keep = np.concatenate(([True], np.diff(whole) > 0))
        log_n = np.log10(whole[keep])
        mag = np.array(d["depth"]["mag"])[keep]
        k_stack = np.log10(n_stack)
        pl = Plot([1, 1e6], [20, 28], [10 ** k for k in range(7)], [20, 22, 24, 26, 28],
                  "images stacked along the right orbit", "faintest magnitude seen  (fainter ↑)",
                  width=6.8, height=4.2, centre=CENTRE, x_log=True, x_fmt=power_label)
        first = log_n <= k_stack
        xs_a = np.append(log_n[first], k_stack)
        ys_a = np.append(mag[first], d["stacked_depth"])
        xs_b = np.insert(log_n[~first], 0, k_stack)
        ys_b = np.insert(mag[~first], 0, d["stacked_depth"])
        line_a = pl.curve(10 ** xs_a, ys_a, P.TEAL)
        line_b = pl.curve(10 ** xs_b, ys_b, P.TEAL)
        t = ValueTracker(0.0)
        rider = always_redraw(lambda: Dot(
            pl.p(10 ** t.get_value(), float(np.interp(t.get_value(), log_n, mag))), radius=0.09,
            color=P.TEAL))
        drop = pl.vline(n_stack, P.TEAL, y_from=20, y_to=d["stacked_depth"], stroke_width=2)
        rubin_line = pl.hline(rubin, P.PURPLE, stroke_width=2)
        rubin_lab = layout.label(f"one Rubin image: {rubin:.1f}", font_size=17, color=P.PURPLE)
        rubin_lab.next_to(pl.p(1, rubin), UP, buff=0.1).align_to(pl.p(1, rubin), LEFT).shift(
            [0.15, 0, 0])
        facts = rows([
            (f"one ZTF image: {single:.1f}", P.FG),
            (f"{n_stack:,} images: {d['stacked_depth']:.1f}", P.TEAL),
            (f"a gain of {d['gain_mag']:.1f} magnitudes", P.TEAL),
        ])
        goal = rows([
            (f"the paper's goal, magnitude {pub['stacked_depth']:.0f},", P.FG),
            (f"needs {round(d['frames_to_27'], -3):,.0f} images", P.FG),
        ])
        side = VGroup(facts, goal).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        side.move_to([4.5, 1.2, 0])
        self.play(FadeIn(pl), FadeIn(facts[0]), run_time=0.8)
        cap = layout.say(self, "Add up many images and fainter things appear", hold=False)
        self.add(rider)
        self.play(Create(line_a), t.animate.set_value(k_stack), run_time=2.0,
                  rate_func=lambda a: a)
        self.play(Create(drop), FadeIn(facts[1]), FadeIn(facts[2]), run_time=0.7)
        self.wait(1.0)
        cap = layout.say(self, f"{n_stack:,} ZTF images reach as deep as one from Rubin", cap,
                         hold=False)
        self.play(Create(rubin_line), FadeIn(rubin_lab), run_time=0.8)
        self.wait(1.2)
        self.play(Create(line_b), t.animate.set_value(float(log_n[-1])), FadeIn(goal),
                  run_time=1.6, rate_func=lambda a: a)
        self.wait(1.4)
        self.remove(rider)

        # 2. but only along the right orbit, so count the orbits and pay for them
        err = 1000.0 * np.array(mm["rate_error"])
        top = float(np.ceil(err[-1]))
        pl2 = Plot([0, top], [0, 1], list(range(int(top) + 1)), [0, 0.25, 0.5, 0.75, 1.0],
                   "error in the assumed motion (milliarcsec per day)", "share of the signal kept",
                   width=6.8, height=4.2, centre=CENTRE, y_fmt=lambda v: f"{100 * v:.0f}%")
        exact = pl2.curve(err, mm["retained_exact"], P.ORANGE)
        quad = VGroup(*[DashedVMobject(seg, num_dashes=30) for seg in
                        pl2.curve(err, mm["retained_quadratic"], P.SUBTLE, stroke_width=2)])
        cell = mm["cell_mas_day"]
        tol = mm["tolerance"]
        mark = VGroup(pl2.hline(tol, P.PURPLE, x_from=0, x_to=cell, stroke_width=2),
                      pl2.vline(cell, P.PURPLE, y_from=0, y_to=tol, stroke_width=2),
                      Dot(pl2.p(cell, tol), radius=0.07, color=P.PURPLE))
        key2 = rows([
            ("signal left in the stack", P.ORANGE),
            ("the paper's approximation", P.SUBTLE),
        ])
        spacing = rows([
            (f"to keep {100 * tol:.0f}%, try an orbit", P.PURPLE),
            (f"every {cell:.1f} milliarcsec per day", P.PURPLE),
        ])
        cost = rows([
            (f"{d['n_trials'] / 1e6:.0f} million trial orbits", P.FG),
            ("(paper: billions)", P.FG),
            (f"false alarms raise the bar from", P.RED),
            (f"{d['baseline_sigma']:.0f}σ to {d['threshold_sigma']:.1f}σ, costing "
             f"{d['penalty_mag']:.1f} mag", P.RED),
            (f"of the {d['gain_mag']:.1f} gained", P.TEAL),
        ])
        side2 = VGroup(key2, spacing, cost).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        side2.move_to([4.6, 0.7, 0])
        self.play(FadeOut(VGroup(pl, line_a, line_b, drop, rubin_line, rubin_lab, side)),
                  FadeOut(cap), FadeIn(pl2), run_time=0.9)
        cap = layout.say(
            self, f"But over {d['baseline_years']:.0f} years a slightly wrong orbit "
            "smears the signal away", hold=False)
        self.play(Create(exact), Create(quad), FadeIn(key2), run_time=1.6)
        self.wait(1.8)
        cap = layout.say(self, "So the trial orbits must be packed this closely", cap,
                         hold=False)
        self.play(Create(mark), FadeIn(spacing), run_time=0.9)
        self.wait(1.6)
        cap = layout.say(self, "That takes many trials, but costs little depth", cap,
                         hold=False)
        self.play(FadeIn(cost[:2]), run_time=0.6)
        self.play(FadeIn(cost[2:]), run_time=0.6)
        self.wait(2.6)

        # 3. what it would do for Planet Nine
        v = np.array(p9["v_mag"])
        found = np.array(p9["p_found"])
        reach = np.array(p9["in_reach"], dtype=bool)
        edges = np.arange(17.0, 26.01, 0.5)
        h_old, _ = np.histogram(v, bins=edges, weights=found)
        h_new, _ = np.histogram(v, bins=edges, weights=np.where(reach, 1.0 - found, 0.0))
        tot, _ = np.histogram(v, bins=edges)
        peak = int(np.ceil(tot.max() / 100.0) * 100)
        ax4, labels4 = widgets.labeled_axes(
            [17, 26, 1], [0, peak, peak // 4], x_label="apparent magnitude V  (fainter →)",
            y_label="predicted planets", y_rotate=True, numbers=True, font_size=26,
            x_length=7.0, y_length=3.7, shift_down=-0.45)
        labels4[1].scale(1.15)
        VGroup(ax4, labels4).shift(LEFT * 2.2)
        bars_old = widgets.histogram(ax4, edges, h_old, color=P.MUTED, opacity=0.6)
        bars_new = widgets.histogram(ax4, edges, h_new, color=P.TEAL, opacity=1.0, base=h_old)
        bars_left = widgets.histogram(ax4, edges, tot - h_old, color=P.ORANGE, opacity=0.6,
                                      base=h_old)
        mark4 = widgets.marker_line(ax4, p9["depth"], (0, peak),
                                    f"a ZTF stack reaches V = {p9['depth']:.1f}",
                                    color=P.TEAL, font_size=17, side=UP)
        key_old = rows([(f"already ruled out  {100 * p9['already']:.0f}%", P.SUBTLE),
                        (f"paper: {100 * pub['already']:.0f}%", P.FG)])
        key_new = rows([(f"a ZTF stack would reach  {100 * p9['new']:.0f}%", P.TEAL),
                        (f"paper: {100 * pub['new']:.0f}%", P.FG)])
        key_left = rows([(f"beyond even that  {100 * p9['remaining']:.0f}%", P.ORANGE)])
        key4 = VGroup(key_old, key_new, key_left).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        key4.move_to([4.6, 1.0, 0])
        self.play(FadeOut(VGroup(pl2, exact, quad, mark, side2)), FadeOut(cap), FadeIn(ax4),
                  FadeIn(labels4), run_time=0.9)
        self.play(FadeIn(bars_old, lag_ratio=0.1), FadeIn(bars_left, lag_ratio=0.1),
                  FadeIn(key_old), run_time=1.2)
        cap = layout.say(self, "A ZTF stack would reach most planets not yet ruled out",
                         hold=False)
        self.play(Create(mark4), run_time=0.6)
        self.play(FadeIn(bars_new, lag_ratio=0.1), FadeIn(key_new), run_time=1.4)
        self.play(FadeIn(key_left), run_time=0.6)
        self.wait(2.4)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Stacking {d['baseline_years']:.0f} years of ZTF would reach most Planet "
                  "Nines still in hiding.", settle=1.0)
