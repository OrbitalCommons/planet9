"""Benakli (2026) -- a Solar-System window for hidden stellar companions.

How massive could a dark companion of the Sun be, at a given distance, without
the planetary ephemerides having noticed? The tidal pull on the planets scales
as M/d^3, so the allowed mass grows as the cube of distance. The crate computes
that envelope (anchored at 5 Earth masses, 500 AU) and the mass of smooth dark
matter enclosed within the same radius, which is tens of thousands of times too
small. Everything is from anim.json -> papers -> p9-2026-stellar-companions.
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
    GrowArrow,
    GrowFromCenter,
    Arrow,
    Polygon,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-stellar-companions"

SUPERSCRIPT = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def rows(items, font_size=17, buff=0.1):
    g = VGroup(*[layout.label(t, font_size=font_size, color=c) for t, c in items])
    return g.arrange(DOWN, buff=buff, aligned_edge=LEFT)


def mass_label(v):
    k = int(round(np.log10(v)))
    return {-2: "0.01", 0: "1", 2: "100"}.get(k, "10" + str(k).translate(SUPERSCRIPT))


class StellarCompanions2026(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        p9 = d["planet_nine"]
        anchor = d["anchor"]
        table = d["table"]
        dist = np.array(d["distance_au"])
        env = np.array(d["envelope_earth"])
        halo = np.array(d["halo_earth"])
        x_lo, x_hi = float(dist[0]), float(dist[-1])
        y_lo, y_hi = 1e-6, 1e4
        near = table[0]
        far = min(table, key=lambda r: abs(r["mass_earth"] - d["envelope_1000"]))
        r_far = far["distance_au"]

        self.add(paper.scene_header(CRATE))

        pl = Plot([x_lo, x_hi], [y_lo, y_hi], [100, 300, 1000, 3000],
                  [1e-6, 1e-4, 1e-2, 1, 100, 1e4], "distance from the Sun (AU)",
                  "mass (Earth masses)", width=6.8, height=4.2, centre=(-1.9, 0.5),
                  x_log=True, y_log=True, x_fmt="{:,.0f}", y_fmt=mass_label)
        bodies = [("Pluto", d["pluto_earth"]), ("Saturn", d["saturn_earth"]),
                  ("Jupiter", d["jupiter_earth"])]
        guides = VGroup()
        for name, m in bodies:
            rule = pl.hline(m, P.SUBTLE, stroke_width=1.2)
            tag = layout.label(name, font_size=16, color=P.SUBTLE)
            tag.next_to(pl.p(x_lo, m), DOWN if name == "Saturn" else UP, buff=0.07)
            tag.align_to(pl.p(x_lo, m), LEFT).shift(RIGHT * 0.12)
            guides.add(VGroup(rule, tag))

        # 1. the heaviest companion the planets' motions allow
        line = pl.curve(dist, env, P.TEAL)
        inside = [(x, y) for x, y in zip(dist, env) if y <= y_hi]
        allowed = Polygon(*[pl.p(x, y) for x, y in inside], pl.p(inside[-1][0], y_lo),
                          pl.p(x_lo, y_lo), stroke_width=0).set_fill(P.TEAL, opacity=0.12)
        barred = Polygon(*[pl.p(x, y) for x, y in inside], pl.p(inside[-1][0], y_hi),
                         pl.p(x_lo, y_hi), stroke_width=0).set_fill(P.RED, opacity=0.12)
        allowed_lab = layout.label("could hide here", font_size=17, color=P.TEAL)
        allowed_lab.move_to(pl.p(1500, 0.2))
        barred_lab = layout.label("the planets would feel it", font_size=17, color=P.RED)
        barred_lab.move_to(pl.p(330, 2500))

        sweep = ValueTracker(np.log10(x_lo))

        def reading():
            x = 10 ** sweep.get_value()
            y = float(10 ** np.interp(np.log10(x), np.log10(dist), np.log10(env)))
            dot = Dot(pl.p(x, y), radius=0.09, color=P.TEAL)
            digits = 2 if y < 1 else (1 if y < 30 else 0)
            txt = layout.label(f"{y:,.{digits}f} M⊕", font_size=18, color=P.TEAL,
                               weight="BOLD")
            txt.next_to(dot, DOWN + RIGHT, buff=0.08)
            return VGroup(dot, txt)

        probe = always_redraw(reading)
        key_env = rows([
            ("heaviest hidden companion", P.TEAL),
            ("the planets' motions allow:", P.TEAL),
            (f"{near['mass_earth']:.1f} M⊕ at {near['distance_au']:,.0f} AU", P.TEAL),
            (f"{far['mass_earth']:.0f} M⊕ at {r_far:,.0f} AU", P.TEAL),
            (f"a Saturn at {d['distance_for_saturn']:,.0f} AU", P.TEAL),
            (f"a Jupiter at {d['distance_for_jupiter']:,.0f} AU", P.TEAL),
        ])
        key_paper = VGroup(
            Dot(radius=0.06, color=P.FG),
            layout.label(f"the paper's table ({far['published_mass_earth']:.0f} M⊕ at "
                         f"{r_far:,.0f} AU)", font_size=16, color=P.FG),
        ).arrange(RIGHT, buff=0.1)
        key_halo = rows([
            ("smooth dark matter", P.RED),
            (f"within {r_far:,.0f} AU:", P.RED),
            (f"{d['halo_1000_pluto']:.2f} of a Pluto", P.RED),
        ])
        side = VGroup(key_env, key_paper, key_halo).arrange(DOWN, buff=0.35, aligned_edge=LEFT)
        side.move_to([4.55, 0.7, 0])

        self.play(FadeIn(pl), FadeIn(guides), run_time=0.8)
        cap = layout.say(self, "A hidden companion of the Sun would tug on the planets",
                         hold=False)
        self.add(probe)
        self.play(Create(line), sweep.animate.set_value(np.log10(d["distance_for_jupiter"])),
                  FadeIn(key_env[:2]), run_time=3.0, rate_func=lambda a: a)
        self.wait(0.8)
        self.remove(probe)
        cap = layout.say(self, "The farther away it sits, the heavier it can be unnoticed", cap,
                         hold=False)
        self.play(FadeIn(allowed), FadeIn(barred), FadeIn(allowed_lab), FadeIn(barred_lab),
                  run_time=0.9)
        self.play(FadeIn(key_env[2:], lag_ratio=0.3), run_time=1.4)
        self.wait(1.4)

        nine = Dot(pl.p(p9["a_au"], p9["mass_earth"]), radius=0.09, color=P.BLUE)
        nine_lab = layout.label("Planet Nine", font_size=17, color=P.BLUE, weight="BOLD")
        nine_lab.next_to(nine, UP + LEFT, buff=0.06)
        paper_pts = VGroup(*[
            Dot(pl.p(r["distance_au"], r["published_mass_earth"]), radius=0.05, color=P.FG)
            for r in table])
        cap = layout.say(
            self, f"The limit is pinned near Planet Nine: {anchor['mass_earth']:.0f} Earth "
            f"masses at {anchor['distance_au']:.0f} AU", cap, hold=False)
        self.play(GrowFromCenter(nine), FadeIn(nine_lab), run_time=0.7)
        self.play(FadeIn(paper_pts, lag_ratio=0.2), FadeIn(key_paper), run_time=1.2)
        self.wait(1.8)

        # 2. smooth dark matter cannot fill it
        halo_line = pl.curve(dist, halo, P.RED)
        gap = Arrow(pl.p(r_far, d["halo_1000_earth"]), pl.p(r_far, far["mass_earth"]), buff=0.1,
                    color=P.FG, stroke_width=3, tip_length=0.2)
        gap_lab = rows([(f"{round(d['halo_shortfall_1000'], -3):,.0f} times", P.FG),
                        ("too little", P.FG)], font_size=17, buff=0.06)
        gap_lab.next_to(gap, RIGHT, buff=0.12).shift(DOWN * 0.15)
        cap = layout.say(self, "Could the galaxy's smooth dark matter be that companion?", cap,
                         hold=False)
        self.play(FadeOut(allowed_lab), Create(halo_line), run_time=1.6)
        self.wait(1.0)
        cap = layout.say(self, f"Inside {r_far:,.0f} AU it adds up to less than one Pluto", cap,
                         hold=False)
        self.play(FadeIn(key_halo), run_time=0.6)
        self.play(GrowArrow(gap), FadeIn(gap_lab), run_time=1.0)
        self.wait(2.4)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "There is room for a dark companion, but only a compact, bound one.",
            settle=1.0)
