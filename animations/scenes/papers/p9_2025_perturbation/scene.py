"""Belyakov & Batygin (2025) -- perturbation theory of scattered-disk stability.

Batygin et al. (2021) explained the scattered disk's chaos with one chain of
2:j resonances with Neptune, the leading (quadrupole) term of Neptune's
potential. Closer to Neptune that chain alone is too sparse to overlap.
Carrying the expansion to octupole order and beyond adds 1:j, 3:j, 4:j...
chains whose islands interleave with the 2:j ones; their mutual overlap is
what makes the nearer orbits chaotic. Reproduced in p9-2025-perturbation: the
resonance chains, their overlap and the onset perihelia are the crate's own
(anim.json -> papers -> p9-2025-perturbation); the paper's boundary fit is
drawn as a labelled comparison.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    Line,
    Polygon,
    RoundedRectangle,
    Scene,
    Transform,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, plot

CRATE = "p9-2025-perturbation"
OLD_FAMILY = 2  # the 2:j chain is the one the 2021 theory used


class Perturbation2025(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        lo, hi = d["comb_window_au"]
        combs = sorted(d["combs"], key=lambda c: c["q_au"])
        comb, comb_far = combs[0], combs[-1]
        self.add(paper.scene_header(CRATE))

        # 1. the resonance families near the headline orbit
        x0, x1 = -4.6, 3.4
        y_axis = -1.75

        def xa(a):
            return x0 + (x1 - x0) * (a - lo) / (hi - lo)

        axis = VGroup(Line([x0, y_axis, 0], [x1, y_axis, 0], color=P.MUTED, stroke_width=2))
        for a in np.arange(lo, hi + 0.1, 5):
            axis.add(Line([xa(a), y_axis - 0.08, 0], [xa(a), y_axis, 0], color=P.MUTED,
                          stroke_width=2))
            axis.add(layout.label(f"{a:.0f}", font_size=17, color=P.SUBTLE)
                     .move_to([xa(a), y_axis - 0.32, 0]))
        axis.add(layout.label("orbit size a (AU)", font_size=19)
                 .move_to([(x0 + x1) / 2, y_axis - 0.72, 0]))

        def box(r, y, col, h=0.42):
            a_l = max(r["a_au"] - r["width_au"], lo)
            a_r = min(r["a_au"] + r["width_au"], hi)
            b = RoundedRectangle(width=max(xa(a_r) - xa(a_l), 0.05), height=h, corner_radius=0.1,
                                 color=col, stroke_width=1.5)
            return b.set_fill(col, opacity=0.3).move_to([(xa(a_l) + xa(a_r)) / 2, y, 0])

        def colour(m):
            return P.ORANGE if m == OLD_FAMILY else P.FG

        def stacked(cb, y):
            return VGroup(*[box(r, y, colour(r["m"]), h=0.5) for r in cb["resonances"]])

        def verdict(line1, line2, col, y):
            return VGroup(
                layout.label(line1, font_size=19, color=col, weight="BOLD"),
                layout.label(line2, font_size=18, color=col),
            ).arrange(DOWN, buff=0.08, aligned_edge=LEFT).move_to([x1 + 0.3, y, 0],
                                                                  aligned_edge=LEFT)

        ys = {1: 2.35, 2: 1.7, 3: 1.05, 4: 0.4}
        rows, tags = {}, {}
        for m, y in ys.items():
            rows[m] = VGroup(*[box(r, y, colour(m)) for r in comb["resonances"] if r["m"] == m])
            tags[m] = layout.label(f"{m}:j", font_size=19, color=colour(m)).next_to(
                [x0, y, 0], LEFT, buff=0.35)
        union_y = -0.75
        union = stacked(comb, union_y)
        union_t = VGroup(
            layout.label("all", font_size=19),
            layout.label("together", font_size=19),
        ).arrange(DOWN, buff=0.06).next_to([x0, union_y, 0], LEFT, buff=0.3)
        who = layout.label(f"an orbit with closest approach {comb['q_au']:.0f} AU",
                           font_size=20, weight="BOLD").move_to([(x0 + x1) / 2, 2.95, 0])
        self.play(FadeIn(axis), FadeIn(who), run_time=0.8)
        cap = layout.say(self, "The 2021 theory used one family of Neptune's resonances.",
                         hold=False)
        self.play(FadeIn(tags[OLD_FAMILY]), Create(rows[OLD_FAMILY], lag_ratio=0.3),
                  run_time=2.0)
        k2 = verdict("islands apart", f"overlap score {comb['overlap_2j_only']:.2f}",
                     P.ORANGE, ys[OLD_FAMILY])
        self.play(FadeIn(k2), run_time=0.6)
        self.wait(1.0)
        cap = layout.say(self, "The new theory adds three more families. They sit in "
                         "the gaps.", cap, hold=False)
        for m in ys:
            if m != OLD_FAMILY:
                self.play(FadeIn(tags[m]), Create(rows[m], lag_ratio=0.15), run_time=1.1)
        self.wait(0.4)
        k_all = verdict("islands overlap", f"score {comb['overlap_all']:.2f}, above 1: chaos",
                        P.RED, union_y)
        cap = layout.say(self, "Stacked together, the islands overlap. This orbit is chaotic.",
                         cap, hold=False)
        falling = VGroup(*[rows[m].copy() for m in ys])
        self.play(FadeIn(union_t), Transform(falling, union), run_time=2.2)
        self.play(FadeIn(k_all), run_time=0.6)
        self.wait(1.2)
        union_far = stacked(comb_far, union_y)
        k_far = verdict("gaps reopen", f"score {comb_far['overlap_all']:.2f}, below 1: calm",
                        P.GREEN, union_y)
        who_far = layout.label(f"an orbit with closest approach {comb_far['q_au']:.0f} AU",
                               font_size=20, weight="BOLD").move_to(who)
        cap = layout.say(self, f"Lift the orbit out to {comb_far['q_au']:.0f} AU and the "
                         "islands shrink apart.", cap, hold=False)
        self.play(Transform(falling, union_far), FadeOut(who), FadeIn(who_far),
                  FadeOut(VGroup(*rows.values(), *tags.values(), k2, k_all)), run_time=2.2)
        self.play(FadeIn(k_far), run_time=0.6)
        self.wait(1.3)

        # 2. where chaos begins, family by family
        on = d["onset"]

        def series(key):
            pts = [(o["a_au"], o[key]) for o in on if o[key] is not None]
            return np.array([p[0] for p in pts]), np.array([p[1] for p in pts])

        a2, q2 = series("q_quadrupole_chain_au")
        aa, qa = series("q_all_chains_au")
        ap, qp = series("q_published_fit_au")
        a_lo, a_hi = float(ap[0]), float(ap[-1])
        q_lo = 10.0 * np.floor(min(q2.min(), qp.min()) / 10.0)
        q_hi = 10.0 * np.ceil(max(qa.max(), qp.max()) / 10.0)
        pl = plot.Plot([a_lo, a_hi], [q_lo, q_hi], np.arange(a_lo, a_hi + 1, 50),
                       np.arange(q_lo, q_hi + 1, 10), "orbit size a (AU)",
                       "closest approach where chaos begins (AU)", width=7.2, height=4.2,
                       centre=(-1.8, 0.55))
        c2 = pl.curve(a2, q2, P.ORANGE, stroke_width=3.5)
        ca = pl.curve(aa, qa, P.FG, stroke_width=4)
        cp = VGroup(*[DashedLine(pl.p(ap[k], qp[k]), pl.p(ap[k + 1], qp[k + 1]),
                                 color=P.TEAL, stroke_width=3) for k in range(len(ap) - 1)])
        gained = Polygon(*[pl.p(x, y) for x, y in zip(aa, qa)],
                         *[pl.p(x, y) for x, y in zip(a2[::-1], q2[::-1])],
                         pl.p(a2[0], q_lo), pl.p(aa[0], q_lo), stroke_width=0).set_fill(P.FG, opacity=0.1)
        key = VGroup(
            layout.label("2021 family alone", font_size=19, color=P.ORANGE),
            layout.label("all families, computed here", font_size=19, color=P.FG),
            layout.label("dashed: the paper's fit", font_size=19, color=P.TEAL),
        ).arrange(DOWN, buff=0.22, aligned_edge=LEFT).move_to([2.5, 1.7, 0], aligned_edge=LEFT)
        self.play(FadeOut(VGroup(axis, falling, union_t, who_far, k_far)), FadeIn(pl),
                  run_time=0.9)
        cap = layout.say(self, "Chaos lies below each line. The 2021 family alone "
                         "reaches this far.", cap, hold=False)
        self.play(Create(c2), FadeIn(key[0]), run_time=1.8)
        self.wait(0.8)
        cap = layout.say(self, "With every family, chaos reaches orbits much farther "
                         "from Neptune.", cap, hold=False)
        self.play(Create(ca), FadeIn(key[1]), run_time=2.0)
        self.play(FadeIn(gained), run_time=0.8)
        self.wait(0.6)
        a_h = d["a_headline_au"]
        q_h, q_pub = d["q_onset_headline_au"], d["q_published_headline_au"]
        dot = Dot(pl.p(a_h, q_h), radius=0.09, color=P.FG).set_z_index(5)
        lab = VGroup(
            layout.label(f"at {a_h:.0f} AU: {q_h:.1f} AU", font_size=20, weight="BOLD"),
            layout.label(f"paper: {q_pub:.1f} AU", font_size=20, color=P.TEAL, weight="BOLD"),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        lab.next_to(key, DOWN, buff=0.5, aligned_edge=LEFT)
        cap = layout.say(self, "The paper's own fit lies close to this calculation.", cap,
                         hold=False)
        self.play(Create(cp), FadeIn(key[2]), run_time=1.8)
        self.play(FadeIn(dot), FadeIn(lab), run_time=0.7)
        self.wait(1.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Near Neptune, chaos comes from many resonance chains crossing, not one.",
            settle=1.0)
