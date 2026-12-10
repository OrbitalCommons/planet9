"""Becker et al. (2017) -- distant objects hop between Planet Nine resonances.

Becker et al. integrate eight distant TNOs under a Monte Carlo suite of Planet
Nines and find that some stay in one mean-motion resonance while others hop
between neighbouring resonances and still keep their anti-aligned orbits. The
reproduction crate (p9-2017-resonance-hopping) gives the analytic reason: each
resonance is an island of finite width in semimajor axis, the islands crowd and
widen toward Planet Nine, and past a computed semimajor axis neighbours overlap
(Chirikov K >= 1), so an object there cannot stay in one. Every width, overlap
parameter, threshold and classification drawn here is the crate's
(anim.json -> papers -> p9-2017-resonance-hopping).
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    LaggedStart,
    Line,
    Rectangle,
    Scene,
    VGroup,
    rate_functions,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, widgets

CRATE = "p9-2017-resonance-hopping"

A_LO, A_HI = 250.0, 720.0   # semimajor-axis window shared by both panels (AU)
STRIP_Y = 2.05              # baseline of the resonance-island strip
BAND_H = 0.42

def island(ax, a, half_width, color, opacity=0.55, a_max=A_HI):
    """A resonance island drawn to scale: centre a, full width 2 * half_width,
    clipped at ``a_max`` (Planet Nine's own orbit)."""
    x0 = ax.c2p(max(a - half_width, A_LO), 0)[0]
    x1 = ax.c2p(min(a + half_width, a_max), 0)[0]
    r = Rectangle(width=max(x1 - x0, 0.02), height=BAND_H, stroke_width=0)
    r.set_fill(color, opacity=opacity)
    r.move_to([(x0 + x1) / 2, STRIP_Y + BAND_H / 2, 0])
    return r


def x_of(ax, a):
    return ax.c2p(a, 0)[0]


class ResonanceHopping2017(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        a9 = d["a9_au"]
        a_hop = d["a_hop"]
        prof_a = np.array(d["profile"]["a_mid_au"])
        prof_k = np.array(d["profile"]["k"])

        self.add(paper.scene_header(CRATE))

        # Shared semimajor-axis frame: crowding of the islands below, islands above.
        ax = widgets.axes([A_LO, A_HI, 50], [-1, 1.5, 0.5], x_length=12.0, y_length=2.7,
                          shift_down=0.0)
        ax.move_to([0.25, -0.75, 0])
        ax.get_x_axis().add_numbers(range(300, 701, 100), font_size=20)
        x_lab = layout.label("average distance of the small body from the Sun (AU)",
                             font_size=17)
        x_lab.next_to(ax, DOWN, buff=0.2)
        base = Line([x_of(ax, A_LO), STRIP_Y, 0], [x_of(ax, A_HI), STRIP_Y, 0],
                    color=P.MUTED, stroke_width=2)
        p9 = Dot([x_of(ax, a9), STRIP_Y, 0], radius=0.09, color=P.BLUE)
        p9_lab = layout.label(f"Planet Nine, {a9:.0f} AU", font_size=16, color=P.BLUE)
        p9_lab.next_to(p9, DOWN, buff=0.14).shift(LEFT * 0.55)
        self.play(Create(base), FadeIn(p9), FadeIn(p9_lab), run_time=0.8)
        p9.set_z_index(3)

        # 1. the familiar resonances are narrow, isolated islands
        simple = [r for r in d["simple"] if r["a_au"] >= A_LO + 15]
        isles = VGroup(*[island(ax, r["a_au"], r["half_width_au"], P.ORANGE) for r in simple])
        names = VGroup(*[
            layout.label(f"{r['p']}:{r['q']}", font_size=16, color=P.ORANGE)
            .next_to(isles[k], UP, buff=0.1)
            for k, r in enumerate(simple)
        ])
        w21 = next(r for r in simple if (r["p"], r["q"]) == (2, 1))
        body_y = STRIP_Y + BAND_H / 2
        body = Dot([x_of(ax, w21["a_au"] - w21["half_width_au"]), body_y, 0], radius=0.07,
                   color=P.GREEN).set_z_index(4)
        cap = layout.say(self, "A resonance holds an orbit inside a narrow band of distance.",
                         hold=False)
        self.play(LaggedStart(*[FadeIn(i) for i in isles], lag_ratio=0.15),
                  FadeIn(names), run_time=1.6)
        self.play(FadeIn(body, scale=2.0), run_time=0.4)
        for _ in range(2):
            self.play(body.animate.set_x(x_of(ax, w21["a_au"] + w21["half_width_au"])),
                      rate_func=rate_functions.there_and_back, run_time=1.3)

        # 2. toward Planet Nine the first-order islands crowd together and widen
        chain = [r for r in d["first_order"] if (r["p"], r["q"]) != (2, 1) and r["a_au"] <= A_HI]
        c_isles = VGroup(*[island(ax, r["a_au"], r["half_width_au"], P.ORANGE, opacity=0.45,
                                  a_max=a9) for r in chain])
        c_names = VGroup(*[
            layout.label(f"{r['p']}:{r['q']}", font_size=16, color=P.ORANGE)
            .next_to(c_isles[k], UP, buff=0.1)
            for k, r in enumerate(chain[:3])
        ])
        dots_lab = layout.label(f"… {chain[-1]['p']}:{chain[-1]['q']}", font_size=16,
                                color=P.ORANGE)
        dots_lab.next_to(c_isles[-1], UP, buff=0.1).shift(LEFT * 0.3)

        y_labels = VGroup(*[
            layout.label(t, font_size=16, color=P.FG).next_to(ax.c2p(A_LO, v), LEFT, buff=0.12)
            for t, v in (("0.1", -1), ("1", 0), ("10", 1))
        ])
        y_title = layout.label("crowding of the bands", font_size=16).rotate(np.pi / 2)
        y_title.next_to(y_labels, LEFT, buff=0.14)
        keep = (prof_a >= A_LO) & (prof_k <= 10 ** 1.5)
        kcurve = widgets.curve(ax, prof_a[keep], np.log10(prof_k[keep]), color=P.ORANGE)
        k1 = DashedLine(ax.c2p(A_LO, 0), ax.c2p(A_HI, 0), color=P.MUTED, stroke_width=2)
        k1_lab = layout.label("above this line, neighbouring bands overlap", font_size=16,
                              color=P.FG)
        k1_lab.next_to(ax.c2p(A_LO, 0), UP + RIGHT, buff=0.1).shift(RIGHT * 0.1)
        self.play(Create(ax), FadeIn(y_labels), FadeIn(y_title), FadeIn(x_lab), Create(k1),
                  FadeIn(k1_lab), run_time=0.9)
        cap = layout.say(self, "Closer to Planet Nine the bands crowd together and widen.", cap,
                         hold=False)
        self.play(LaggedStart(*[FadeIn(i) for i in c_isles], lag_ratio=0.08),
                  FadeIn(c_names), FadeIn(dots_lab), Create(kcurve), run_time=3.4)

        # 3. the overlap edge: an orbit past it wanders from band to band
        hop_line = DashedLine([x_of(ax, a_hop), ax.c2p(0, -1)[1], 0],
                              [x_of(ax, a_hop), STRIP_Y + BAND_H + 0.05, 0],
                              color=P.RED, stroke_width=2.5)
        zone = Rectangle(width=x_of(ax, a9) - x_of(ax, a_hop), height=BAND_H + 0.16,
                         stroke_width=0).set_fill(P.RED, opacity=0.14)
        zone.move_to([(x_of(ax, a_hop) + x_of(ax, a9)) / 2, STRIP_Y + BAND_H / 2, 0])
        hop_dot = Dot(ax.c2p(a_hop, np.log10(np.interp(a_hop, prof_a, prof_k))),
                      radius=0.07, color=P.RED)
        hop_lab = layout.label(f"bands overlap\nbeyond {a_hop:.0f} AU", font_size=16,
                               color=P.RED)
        hop_lab.next_to(ax.c2p(a_hop, 0.9), LEFT, buff=0.25)
        cap = layout.say(
            self, f"Past {a_hop:.0f} AU the bands overlap, and an orbit can hop between them.",
            cap, hold=False)
        self.play(Create(hop_line), FadeIn(zone), FadeIn(hop_dot), FadeIn(hop_lab),
                  run_time=0.9)
        inside = [r["a_au"] for r in chain if a_hop < r["a_au"] < a9]
        stops = [inside[k] for k in (0, 3, 1, 5, 2, 4) if k < len(inside)]
        self.play(body.animate.set_x(x_of(ax, stops[0])), run_time=1.0)
        for a in stops[1:]:
            self.play(body.animate.set_x(x_of(ax, a)), run_time=0.45)
            self.wait(0.15)

        stage1 = VGroup(ax, y_labels, y_title, x_lab, k1, k1_lab, kcurve, hop_line, zone, hop_dot,
                        hop_lab, base, p9, p9_lab, isles, names, c_isles, c_names,
                        dots_lab, body)
        self.play(FadeOut(stage1), run_time=0.5)

        # 4. which of the observed distant objects reach the overlap zone
        rows = sorted(d["sample"], key=lambda s: s["big_q_au"])
        ax2 = widgets.axes([0, 1000, 100], [0, len(rows) + 1, 1], x_length=9.0, y_length=4.5,
                           shift_down=0.0)
        ax2.move_to([0.2, 0.8, 0])
        ax2.get_x_axis().add_numbers(range(0, 1001, 200), font_size=20)
        ax2.get_y_axis().set_opacity(0)
        x2_lab = layout.label("distance from the Sun (AU)", font_size=17)
        x2_lab.next_to(ax2, DOWN, buff=0.3)
        z0, z1 = ax2.c2p(a_hop, 0), ax2.c2p(a9, len(rows))
        zone2 = Rectangle(width=z1[0] - z0[0], height=z1[1] - z0[1], stroke_width=0)
        zone2.set_fill(P.RED, opacity=0.14).move_to([(z0[0] + z1[0]) / 2, (z0[1] + z1[1]) / 2, 0])
        zone2_lab = layout.label("overlap zone", font_size=16, color=P.RED)
        zone2_lab.next_to(zone2, UP, buff=0.1).align_to(zone2, RIGHT)
        p9_line = DashedLine(ax2.c2p(a9, 0), ax2.c2p(a9, len(rows)), color=P.BLUE,
                             stroke_width=2)
        p9_lab2 = layout.label("Planet Nine", font_size=16, color=P.BLUE)
        p9_lab2.next_to(p9_line.get_end(), UP + RIGHT, buff=0.1).shift(RIGHT * 0.1)

        bars = VGroup()
        tags = VGroup()
        odd_ones = []
        for k, s in enumerate(rows):
            y = k + 0.5
            hop = s["state"] == "Hopping"
            col = P.ORANGE if hop else P.GREEN
            ln = Line(ax2.c2p(s["q_au"], y), ax2.c2p(s["big_q_au"], y), color=col, stroke_width=4)
            name = layout.label(s["name"], font_size=16, color=P.FG)
            name.next_to(ax2.c2p(0, y), LEFT, buff=0.15)
            bars.add(VGroup(name, ln))
            if s["published_verdict"] is not None:
                paper_hops = "may migrate" in s["published_verdict"]
                agree = paper_hops == hop
                if not agree:
                    odd_ones.append(s["name"])
                verdict = "may hop" if paper_hops else "tends to stay"
                t = layout.label(f"paper: {verdict}", font_size=16,
                                 color=P.FG if agree else P.RED)
                # a bar that ends inside the zone gets its tag beyond Planet Nine's line
                clear = a9 if a_hop - 40 < s["big_q_au"] < a9 else s["big_q_au"]
                t.next_to(ax2.c2p(clear, y), RIGHT, buff=0.15)
                tags.add(t)
        key = VGroup(
            layout.label("bar: nearest to farthest point", font_size=16, color=P.FG),
            layout.label("orange: reaches the overlap zone", font_size=16, color=P.ORANGE),
            layout.label("green: stays clear of overlap", font_size=16, color=P.GREEN),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        key.next_to(ax2.c2p(a9 + 30, 1.5), RIGHT, buff=0)
        self.play(Create(ax2), FadeIn(x2_lab), FadeIn(zone2), FadeIn(zone2_lab),
                  Create(p9_line), FadeIn(p9_lab2), FadeIn(key[0]), run_time=0.9)
        cap = layout.say(
            self, f"{d['n_hopping']} of {d['n_sample']} known orbits swing out into "
            "the overlap zone.", cap, hold=False)
        self.play(LaggedStart(*[FadeIn(b[0]) for b in bars], lag_ratio=0.1),
                  LaggedStart(*[Create(b[1]) for b in bars], lag_ratio=0.1),
                  FadeIn(key[1:]), run_time=3.2)
        self.wait(0.6)
        n_agree = len(tags) - len(odd_ones)
        cap = layout.say(
            self, f"The paper's own runs agree on {n_agree} of these {len(tags)}, "
            f"but not on {' or '.join(odd_ones)}.", cap, hold=False)
        self.play(LaggedStart(*[FadeIn(t, shift=LEFT * 0.15) for t in tags], lag_ratio=0.4),
                  run_time=2.4)
        self.wait(1.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Reaching the overlap zone permits hopping; it does not guarantee it.",
            settle=1.0)
