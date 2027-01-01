"""Batygin, Mardling & Nesvorny (2021) -- the stability boundary of the scattered disk.

A long, eccentric orbit feels Neptune only near perihelion. Each passage is a
kick, and the kicks organise into an infinite chain of 2:j resonances with
Neptune. When the perihelion is low the resonances are wide enough to overlap
and the orbit wanders chaotically; when it is high they separate and the orbit
is frozen. The overlap condition gives a closed-form critical perihelion.
Reproduced in p9-2021-stability: the resonance chains, the Sun + Neptune
N-body tracks and the boundary curve are the crate's own (anim.json -> papers
-> p9-2021-stability).
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    Line,
    Polygon,
    RoundedRectangle,
    Scene,
    Transform,
    ValueTracker,
    VGroup,
    always_redraw,
    linear,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, plot

CRATE = "p9-2021-stability"


class Stability2021(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        a_ref = d["a_ref_au"]
        qc = d["q_crit_headline_au"]
        self.add(paper.scene_header(CRATE))

        def colour(q):
            return P.ORANGE if q < qc else P.GREEN

        # 1. Neptune's resonances near the reference orbit, at two perihelia
        chains = sorted(d["chains"], key=lambda c: -c["q_au"])
        spans = [(r["a_au"] - r["half_width_au"], r["a_au"] + r["half_width_au"])
                 for ch in chains for r in ch["resonances"]]
        lo = float(np.floor(min(s[0] for s in spans)))
        hi = float(np.ceil(max(s[1] for s in spans)))
        x0, x1 = -3.3, 6.2
        y_axis = -1.7

        def xa(a):
            return x0 + (x1 - x0) * (a - lo) / (hi - lo)

        axis = VGroup(Line([x0, y_axis, 0], [x1, y_axis, 0], color=P.MUTED, stroke_width=2))
        for a in np.arange(5 * np.ceil(lo / 5), hi + 0.1, 5):
            axis.add(Line([xa(a), y_axis - 0.08, 0], [xa(a), y_axis, 0], color=P.MUTED,
                          stroke_width=2))
            axis.add(layout.label(f"{a:.0f}", font_size=17, color=P.SUBTLE)
                     .move_to([xa(a), y_axis - 0.32, 0]))
        axis.add(layout.label("orbit size a (AU)", font_size=19)
                 .move_to([(x0 + x1) / 2, y_axis - 0.75, 0]))

        def row(ch, y):
            g = VGroup()
            for r in ch["resonances"]:
                w = xa(r["a_au"] + r["half_width_au"]) - xa(r["a_au"] - r["half_width_au"])
                box = RoundedRectangle(width=w, height=0.6, corner_radius=0.12,
                                       color=colour(ch["q_au"]), stroke_width=2)
                g.add(box.set_fill(colour(ch["q_au"]), opacity=0.28)
                      .move_to([xa(r["a_au"]), y, 0]))
            return g

        def tag(ch, y, verdict):
            return VGroup(
                layout.label(f"closest approach {ch['q_au']:.0f} AU", font_size=18,
                             color=colour(ch["q_au"]), weight="BOLD"),
                layout.label(verdict, font_size=18, color=colour(ch["q_au"])),
            ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to([-6.6, y, 0],
                                                                  aligned_edge=LEFT)

        y_far, y_near = 1.7, 0.0
        far_row, near_row = row(chains[0], y_far), row(chains[1], y_near)
        far_tag = tag(chains[0], y_far, "islands apart")
        near_tag = tag(chains[1], y_near, "islands overlap")
        self.play(FadeIn(axis), run_time=0.7)
        cap = layout.say(self, f"Neptune's resonances with a far orbit sit "
                         f"{d['spacing_au']:.1f} AU apart.", hold=False)
        self.play(FadeIn(far_row, lag_ratio=0.15), FadeIn(far_tag), run_time=2.2)
        self.wait(1.2)
        moving = far_row.copy()
        cap = layout.say(self, "Dip closer to Neptune and each island widens until "
                         "they overlap.", cap, hold=False)
        self.play(Transform(moving, near_row), FadeIn(near_tag), run_time=2.8)
        self.wait(1.4)

        # 2. the same two perihelia under Sun + Neptune, integrated
        nb = sorted(d["nbody"], key=lambda n: -n["q_au"])
        n_pts = len(nb[0]["a_au"][0])
        t_myr = np.arange(n_pts) * nb[0]["dt_myr"]
        t_end = float(np.round(t_myr[-1], 1))
        every = np.concatenate([np.ravel(run["a_au"]) for run in nb])
        a_lo = 100.0 * np.floor(every.min() / 100.0)
        a_hi = 100.0 * np.ceil(every.max() / 100.0)
        prog = ValueTracker(0.0)
        panels = VGroup()
        live = []
        for k, run in enumerate(nb):
            col = colour(run["q_au"])
            pl = plot.Plot([0, t_end], [a_lo, a_hi], np.linspace(0, t_end, 5),
                           np.arange(a_lo, a_hi + 1, 100), "time (million years)",
                           "orbit size a (AU)", width=4.6, height=3.5,
                           centre=(-3.1 + 6.6 * k, 0.5))
            head = layout.label(f"closest approach {run['q_au']:.0f} AU", font_size=20,
                                color=col, weight="BOLD")
            head.move_to([-3.1 + 6.6 * k, 2.6, 0])
            panels.add(VGroup(pl, head))

            def tracks(pl=pl, run=run, col=col):
                m = max(2, int(prog.get_value() * (n_pts - 1)) + 1)
                return VGroup(*[pl.curve(t_myr[:m], tr[:m], col, stroke_width=2.0)
                                for tr in run["a_au"]])
            live.append(always_redraw(tracks))
        self.play(FadeOut(VGroup(axis, far_row, moving, far_tag, near_tag)),
                  FadeIn(panels), run_time=0.9)
        self.add(*live)
        n_orb = len(nb[0]["a_au"])
        cap = layout.say(self, f"Follow {n_orb} orbits at each distance, with only the Sun "
                         "and Neptune.", cap, hold=False)
        self.play(prog.animate.set_value(0.45), run_time=4.5, rate_func=linear)
        cap = layout.say(self, "The far ones stay put. The close ones wander without "
                         "pattern.", cap, hold=False)
        self.play(prog.animate.set_value(1.0), run_time=5.0, rate_func=linear)
        for m in live:
            m.clear_updaters()

        # 3. the boundary
        b = d["boundary"]
        ba, bq = np.array(b["a_au"]), np.array(b["q_crit_au"])
        b_lo, b_hi, q_top = 200.0, float(ba[-1]), 90.0
        pl3 = plot.Plot([b_lo, b_hi], [0, q_top], np.arange(b_lo, b_hi + 1, 200),
                        np.arange(0, q_top + 1, 30), "orbit size a (AU)",
                        "closest approach to the Sun q (AU)", width=8.8, height=4.2,
                        centre=(-0.6, 0.55))
        crit = pl3.curve(ba, bq, P.ORANGE, stroke_width=4)
        zone = Polygon(*[pl3.p(x, y) for x, y in zip(ba, bq)], pl3.p(b_hi, 0), pl3.p(ba[0], 0),
                       stroke_width=0).set_fill(P.ORANGE, opacity=0.14)
        above = layout.label("stable: out of Neptune's reach", font_size=19, color=P.GREEN)
        above.move_to(pl3.p(1150, 80))
        below = layout.label("chaotic: Neptune scatters these", font_size=19, color=P.ORANGE)
        below.move_to(pl3.p(1150, 22))
        self.play(FadeOut(VGroup(panels, *live)), FadeIn(pl3), run_time=0.9)
        cap = layout.say(self, "Overlap sets a boundary that rises slowly with orbit size.",
                         cap, hold=False)
        self.play(Create(crit), run_time=2.0)
        self.play(FadeIn(zone), FadeIn(below), run_time=0.7)
        self.play(FadeIn(above), run_time=0.7)
        mark = Dot(pl3.p(a_ref, qc), radius=0.07, color=P.FG).set_z_index(5)
        mark_l = layout.label(f"{qc:.0f} AU for a {a_ref:.0f} AU orbit", font_size=18,
                              color=P.ORANGE, weight="BOLD")
        mark_l.next_to(mark, RIGHT, buff=0.45).shift(DOWN * 0.42)
        self.play(FadeIn(mark), FadeIn(mark_l), run_time=0.6)
        self.wait(0.6)
        dots = VGroup(*[
            Dot(pl3.p(o["a_au"], o["q_au"]), radius=0.08,
                color=P.ORANGE if o["chaotic"] else P.GREEN).set_z_index(4)
            for o in sorted(d["objects"], key=lambda o: o["chaotic"])
            if o["in_boundary_plot"]])
        cap = layout.say(self, f"This window contains {d['n_objects_in_plot']} reference orbits; "
                         f"{d['n_chaotic_in_plot']} fall below the boundary.", cap, hold=False)
        self.play(FadeIn(dots, lag_ratio=0.3), run_time=3.0)
        self.wait(1.6)
        cap = layout.say(self, f"{d['n_objects_outside_plot']} reference orbit lies beyond this plotted range.", cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Neptune's chaos ends near {qc:.0f} AU closest approach "
                  f"(for a {a_ref:.0f} AU orbit).", settle=1.0)
