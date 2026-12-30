"""Eldadi & Loeb (2026) -- a framework for applying the Loeb-Turner alpha-slope
test to archival photometry of trans-Neptunian objects.

Flux against heliocentric distance follows a power law, F ~ d^alpha: -4 for
reflected sunlight, -2 for a body that shines by itself. The crate fits alpha
by regression; here it recovers both slopes from the p9-core flux laws, and
shows how little calibration drift it takes to corrupt the fit when a body
barely changes distance. The census counts are the paper's.
Everything is from anim.json -> papers -> p9-2026-alpha-slope.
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
    GrowFromEdge,
    Indicate,
    Rectangle,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-alpha-slope"
CENTRE = (-1.9, 0.5)


def rows(items, font_size=17, buff=0.1):
    g = VGroup(*[layout.label(t, font_size=font_size, color=c) for t, c in items])
    return g.arrange(DOWN, buff=buff, aligned_edge=LEFT)


def fraction_label(v):
    k = int(round(-np.log10(v)))
    return "1" if k == 0 else f"1/{10 ** k:,}"


class AlphaSlope2026(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        th = d["theory"]
        pluto = d["pluto"]
        fn = d["funnel"]

        self.add(paper.scene_header(CRATE))

        # 1. two laws, two slopes
        laws = d["laws"]
        dist = np.array(laws["distance_au"])
        pl = Plot([28, 125], [10 ** -2.6, 10 ** 0.2], [30, 40, 60, 80, 120], [1, 0.1, 0.01],
                  "distance from the Sun (AU)", "brightness, relative to 30 AU", width=6.8,
                  height=4.2, centre=CENTRE, x_log=True, y_log=True, y_fmt=fraction_label)
        refl = pl.curve(dist, laws["reflected"], P.GREEN)
        self_l = pl.curve(dist, laws["thermal"], P.ORANGE)
        key_r = rows([
            ("reflected sunlight:", P.GREEN),
            ("out to the body, and back", P.GREEN),
            (f"fitted slope {d['alpha_reflected']:.1f}", P.GREEN),
        ])
        key_s = rows([
            ("shining by itself:", P.ORANGE),
            ("one way only", P.ORANGE),
            (f"fitted slope {d['alpha_thermal']:.1f}", P.ORANGE),
        ])
        key = VGroup(key_r, key_s).arrange(DOWN, buff=0.45, aligned_edge=LEFT)
        key.move_to([4.5, 1.2, 0])
        self.play(FadeIn(pl), run_time=0.8)
        cap = layout.say(self, "A body lit by the Sun fades fast as it moves away",
                         hold=False)
        self.play(Create(refl), FadeIn(key_r), run_time=1.5)
        self.wait(1.2)
        cap = layout.say(self, "One that shines by itself fades more slowly", cap, hold=False)
        self.play(Create(self_l), FadeIn(key_s), run_time=1.5)
        self.wait(1.2)
        cap = layout.say(self, "So the slope tells you how a body shines", cap)

        # 2. the lever arm is short, so calibration decides the slope
        drift = np.array(pluto["drift_mag"])
        alpha = np.array(pluto["alpha"])
        order = np.argsort(drift)
        dx, ay = drift[order], alpha[order]
        tol = th["tolerance"]
        pl2 = Plot([-1, 1], [-7, -1], [-1, 0, 1], [-6, -4, -2],
                   "calibration drift across the record (magnitudes)", "fitted slope",
                   width=6.8, height=4.2, centre=CENTRE,
                   x_fmt=lambda v: "0" if v == 0 else f"{v:+g}")
        win_r = pl2.band(-1, 1, th["reflected"] - tol, th["reflected"] + tol, P.GREEN,
                         opacity=0.2)
        win_s = pl2.band(-1, 1, th["self_luminous"] - tol, th["self_luminous"] + tol, P.ORANGE,
                         opacity=0.2)
        win_r_lab = layout.label("reads as reflected", font_size=17, color=P.GREEN)
        win_r_lab.move_to(pl2.p(0.55, th["reflected"]))
        win_s_lab = layout.label("reads as self-luminous", font_size=17, color=P.ORANGE)
        win_s_lab.move_to(pl2.p(0.45, th["self_luminous"]))
        line = pl2.curve(dx, ay, P.FG)
        true = Dot(pl2.p(0, pluto["alpha_clean"]), radius=0.08, color=P.GREEN)
        flip_x, flip_y = pluto["drift_to_flip_mag"], th["self_luminous"] - tol
        flip = Dot(pl2.p(flip_x, flip_y), radius=0.08, color=P.ORANGE)
        drop = pl2.vline(flip_x, P.ORANGE, y_from=-7, y_to=flip_y, stroke_width=2)
        drop_lab = layout.label(f"{abs(flip_x):.2f} mag", font_size=17, color=P.ORANGE,
                                weight="BOLD")
        drop_lab.next_to(pl2.p(flip_x, -6.4), LEFT, buff=0.12)
        lever = d["lever"]
        key_p = rows([
            (f"Pluto, {pluto['range_au'][0]:.0f} to {pluto['range_au'][1]:.0f} AU:", P.FG),
            (f"{d['calibration_step_mag']:g} mag of drift moves", P.FG),
            (f"the slope {abs(pluto['alpha_per_tenth_mag']):.2f}", P.FG),
        ])
        key_f = rows([
            (f"{abs(flip_x):.2f} mag turns reflected", P.ORANGE),
            ("into self-luminous", P.ORANGE),
        ])
        key_l = rows([
            (f"a body whose distance", P.RED),
            (f"changes {100 * (lever['span'][0] - 1):.0f}%: {d['calibration_step_mag']:g} mag", P.RED),
            (f"moves the slope {lever['alpha_error_per_tenth_mag'][0]:.1f}", P.RED),
        ])
        key2 = VGroup(key_p, key_f, key_l).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        key2.move_to([4.5, 0.8, 0])
        sweep = ValueTracker(0.0)
        probe = always_redraw(lambda: Dot(
            pl2.p(sweep.get_value(), float(np.interp(sweep.get_value(), dx, ay))),
            radius=0.09, color=P.FG))
        self.play(FadeOut(VGroup(pl, refl, self_l, key)), FadeOut(cap), FadeIn(pl2),
                  FadeIn(win_r), FadeIn(win_s), FadeIn(win_r_lab), FadeIn(win_s_lab),
                  run_time=0.9)
        self.play(FadeIn(true, scale=1.6), FadeIn(key_p[0]), run_time=0.6)
        cap = layout.say(self, "Pluto's distance changes little, so calibration can tilt "
                         "the fit", hold=False)
        self.play(Create(line), FadeIn(key_p[1:]), run_time=1.4)
        self.wait(1.4)
        cap = layout.say(
            self, f"A drift of {abs(flip_x):.2f} magnitudes makes Pluto look self-luminous",
            cap, hold=False)
        self.add(probe)
        self.play(sweep.animate.set_value(flip_x), run_time=1.8)
        self.play(Create(drop), FadeIn(flip), FadeIn(drop_lab), FadeIn(key_f), run_time=0.8)
        self.remove(probe)
        self.wait(1.4)
        cap = layout.say(self, "Bodies that move even less are far more fragile", cap,
                         hold=False)
        self.play(FadeIn(key_l), run_time=0.7)
        self.wait(2.2)

        # 3. the census of the archive (the paper's counts)
        x0, full = -6.2, 7.0
        stages = [
            (fn["candidate_bins"], "bins: object × observatory × band", P.MUTED),
            (fn["pass_q1_q3"], "enough epochs and distance range", P.MUTED),
            (fn["pass_q4_q6"], "a clean, decisive fit", P.FG),
        ]
        bars = VGroup()
        for k, (n, text, col) in enumerate(stages):
            w = full * np.log10(n) / np.log10(stages[0][0])
            bar = Rectangle(width=w, height=0.45, stroke_width=0).set_fill(col, opacity=0.4)
            bar.move_to([x0 + w / 2, 2.5 - 0.75 * k, 0])
            num = layout.label(f"{n:,}", font_size=20, color=P.FG, weight="BOLD")
            num.next_to(bar, RIGHT, buff=0.15)
            lab = layout.label(text, font_size=17, color=P.FG).next_to(num, RIGHT, buff=0.2)
            bars.add(VGroup(bar, num, lab))
        scale_note = layout.label("(bar length: logarithmic)", font_size=16, color=P.SUBTLE)
        scale_note.next_to(bars[2][2], RIGHT, buff=0.5)
        parts = [
            (fn["reflected"], "reflected", P.GREEN, P.GREEN),
            (fn["self_luminous"], "self-luminous", P.ORANGE, P.ORANGE),
            (fn["anomalous"], "neither", P.MUTED, P.SUBTLE),
        ]
        split = VGroup()
        cursor, wide = x0, 12.4
        for n, text, col, ink in parts:
            w = wide * n / fn["pass_q4_q6"]
            seg = Rectangle(width=w, height=0.55, stroke_width=1, color=P.BG)
            seg.set_fill(col, opacity=0.75).move_to([cursor + w / 2, -0.35, 0])
            tag = layout.label(f"{n}  {text}", font_size=17, color=ink, weight="BOLD")
            tag.next_to(seg, DOWN, buff=0.12)
            split.add(VGroup(seg, tag))
            cursor += w
        split_head = layout.label(f"the {fn['pass_q4_q6']} clean fits, by slope", font_size=17,
                                  color=P.FG)
        split_head.next_to(split[0][0], UP, buff=0.12, aligned_edge=LEFT)
        verdict = layout.label(
            f"Pluto: {pluto['bins']} bins, {pluto['recoveries']} recover the reflected slope",
            font_size=20, color=P.RED, weight="BOLD")
        verdict.move_to([0, -1.9, 0])
        self.play(FadeOut(VGroup(pl2, win_r, win_s, win_r_lab, win_s_lab, line, true, flip, drop,
                                 drop_lab, key2)), FadeOut(cap),
                  GrowFromEdge(bars[0][0], LEFT), FadeIn(bars[0][1:]), run_time=0.9)
        cap = layout.say(
            self, f"The archive: {fn['tnos']} distant objects, six quality cuts "
            "(counts: paper)", hold=False)
        for row in bars[1:]:
            self.play(GrowFromEdge(row[0], LEFT), FadeIn(row[1:]), run_time=0.7)
        self.play(FadeIn(scale_note), run_time=0.3)
        self.wait(1.0)
        cap = layout.say(self, "Most of the clean fits match neither law", cap, hold=False)
        self.play(FadeIn(split_head), run_time=0.3)
        for part in split:
            self.play(GrowFromEdge(part[0], LEFT), FadeIn(part[1]), run_time=0.6)
        self.wait(1.2)
        cap = layout.say(
            self, f"All {fn['self_luminous']} self-luminous fits come from one survey: "
            "calibration, not physics", cap, hold=False)
        self.play(Indicate(split[1][0], color=P.ORANGE, scale_factor=1.15), run_time=1.2)
        self.wait(1.6)
        cap = layout.say(self, "Even Pluto, known to reflect, fails the test", cap, hold=False)
        self.play(FadeIn(verdict, scale=1.1), run_time=0.7)
        self.wait(2.0)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "The archive cannot run the test cleanly, even on Pluto. Rubin can.",
            settle=1.0)
