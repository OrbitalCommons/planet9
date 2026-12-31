"""Torres (2025): one Sun-like star passing a debris disk around the Sun and
its giant planets.

Data: anim.json -> papers -> p9-2025-oort-structures (single flybys with the
four planets: the extended disk at four inclinations, the compact disk at 0°;
reduced particle counts). The cluster runs are stand-ins and appear only as
context.
"""
from manim import (DOWN, LEFT, UP, Create, Dot, FadeIn, FadeOut, GrowFromEdge, Indicate,
                   Line, Rectangle, Scene, VGroup)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2025-oort-structures"
Y_TOP = 3e4  # where unbound particles are parked, above the bound range


def pct(x):
    return f"{100 * x:.1f}%"


class OortStructures2025(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))

        # 1. every particle of the 0° flyby: where it started, where it ended
        a_in, a_out = d["extended_disk_au"]
        lo, hi = d["inner_oort_au"]
        pl = Plot((a_in, a_out), (20, Y_TOP), [a_in, 80, 120, 160, a_out],
                  [30, 100, 1000, 1e4], "starting orbit size (AU)", "orbit size after (AU)",
                  y_log=True, y_fmt=lambda v: f"{v:,.0f}", width=7.0, height=3.6,
                  centre=(-1.8, 0.55))
        oort = pl.band(a_in, a_out, lo, hi, P.TEAL, opacity=0.12)
        gone = pl.band(a_in, a_out, 1.4e4, Y_TOP, P.RED, opacity=0.12)
        start = VGroup()
        moves = []
        for p in d["particles_0deg"]:
            dot = Dot(pl.p(p["a0"], p["a0"]), radius=0.03, color=P.GREEN)
            start.add(dot)
            if p["unbound"]:
                y, col = Y_TOP * 0.8, P.RED
            elif p["a"] is not None:
                y = p["a"]
                col = P.TEAL if lo <= y <= hi else P.GREEN
            else:
                moves.append(FadeOut(dot))
                continue
            moves.append(dot.animate.move_to(pl.p(p["a0"], min(y, Y_TOP * 0.8))).set_color(col))
        scope = layout.label(
            f"one solar-mass star, closest approach {d['extended_q_au']:g} AU, in the disk's plane; "
            f"{d['n_extended']} of the paper's {d['paper_n']} particles", font_size=18,
            color=P.SUBTLE).move_to([0, 2.9, 0])
        keys = VGroup(
            layout.label("red: thrown out of the Solar System", font_size=17, color=P.RED),
            layout.label(f"teal: inner Oort cloud, {lo:g}–{hi:,.0f} AU", font_size=17,
                         color=P.TEAL),
            layout.label("green: still in the disk", font_size=17, color=P.GREEN),
        ).arrange(DOWN, buff=0.15, aligned_edge=LEFT).move_to([4.5, 1.6, 0])
        self.play(FadeIn(pl), FadeIn(scope), FadeIn(oort), FadeIn(gone), run_time=1)
        cap = layout.say(self, "A disk of small bodies with the giant planets inside it, before the star arrives",
                         hold=False)
        self.play(FadeIn(start, lag_ratio=0.002), run_time=1.5)
        self.wait(2.0)
        cap = layout.say(self, "The star unbinds the outer disk and lifts some orbits into an inner Oort cloud",
                         cap, hold=False)
        self.play(*moves, FadeIn(keys), run_time=3.5)
        self.wait(2.0)

        # 2. unbound share against inclination: ours (with planets) and the paper's
        rows = d["extended"]
        top = 0.3
        x0, width = -2.3, 6.5
        bars = VGroup()
        for j, r in enumerate(rows):
            y = 2.1 - 0.78 * j
            name = layout.label(f"star tilted {r['inc_deg']:g}°", font_size=18).next_to([x0, y, 0], LEFT,
                                                                                    buff=0.25)
            bar = Rectangle(width=max(width * r["f_ej"] / top, 0.02), height=0.36, stroke_width=0)
            bar.set_fill(P.RED, opacity=0.7).move_to([x0, y, 0], aligned_edge=LEFT)
            span = (max(r["published_f_ej"] - r["tol_3sigma"], 0), r["published_f_ej"] + r["tol_3sigma"])
            band = Rectangle(width=width * (span[1] - span[0]) / top, height=0.56, stroke_width=0)
            band.set_fill(P.FG, opacity=0.12).move_to([x0 + width * span[0] / top, y, 0],
                                                      aligned_edge=LEFT)
            tick = Line([x0 + width * r["published_f_ej"] / top, y - 0.3, 0],
                        [x0 + width * r["published_f_ej"] / top, y + 0.3, 0],
                        color=P.FG, stroke_width=4)
            nums = layout.label(f"{pct(r['f_ej'])}; paper {pct(r['published_f_ej'])}",
                                font_size=17, color=P.SUBTLE).move_to([x0 + width + 1.0, y, 0])
            bars.add(VGroup(name, bar, band, tick, nums))
        key2 = layout.label("white tick: paper; grey band: 3σ counting noise of both samples",
                            font_size=17, color=P.SUBTLE).move_to([0.3, 2.75, 0])
        self.play(FadeOut(VGroup(pl, oort, gone, keys, scope, start)), run_time=0.6)
        cap = layout.say(self, "Tilt the star's path: the unbound share falls as in the paper, every tilt within noise",
                         cap, hold=False)
        self.play(*[GrowFromEdge(b[1], LEFT) for b in bars],
                  *[FadeIn(VGroup(b[0], b[2], b[3], b[4])) for b in bars], FadeIn(key2),
                  run_time=1.8)
        self.wait(3.0)

        # 3. the compact disk misses; the cluster runs are context only
        box = paper.result_readout(f"compact disk, star at {d['compact_q_au']:g} AU",
                                   f"{pct(d['compact_f_ej_0deg'])} unbound", P.RED)
        box.move_to([-2.6, -1.35, 0])
        pub = VGroup(
            layout.label(f"paper: {pct(d['published_compact_f_ej_0deg'])}", font_size=18,
                         color=P.FG),
            layout.label(f"ours is {d['compact_ratio']:.1f} times higher", font_size=18,
                         color=P.RED, weight="BOLD"),
            layout.label("cluster runs: stand-in histories, not compared", font_size=17,
                         color=P.SUBTLE),
        ).arrange(DOWN, buff=0.12, aligned_edge=LEFT).next_to(box, buff=0.5)
        cap = layout.say(self, "A closer star past a smaller disk unbinds far more than the paper finds", cap,
                         hold=False)
        self.play(FadeIn(box, shift=UP * 0.1), FadeIn(pub), run_time=1)
        self.play(Indicate(box, scale_factor=1.04), run_time=1.2)
        self.wait(2.5)
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(
            self, f"Unbound: {pct(d['extended_f_ej_0deg'])} (paper "
            f"{pct(d['published_extended_f_ej_0deg'])}); compact disk "
            f"{d['compact_ratio']:.1f} times the paper's.", settle=1)
