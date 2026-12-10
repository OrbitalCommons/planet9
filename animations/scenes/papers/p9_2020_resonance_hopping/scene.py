"""Khain, Becker & Adams (2020) -- the resonance hopping effect.

In simulations, distant objects jump abruptly from one resonance with Planet
Nine to another. The paper traces the jumps to Neptune: its kicks at each
perihelion passage make the semi-major axis random-walk across the ladder of
Planet Nine resonances, and the anti-aligned objects survive whether or not
they sit in one. Reproduced in p9-2020-resonance-hopping: the resonance
ladder, the random walk (Neptune's diffusion coefficient) and the classified
synthetic belt are the crate's own (anim.json -> papers ->
p9-2020-resonance-hopping).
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
    Indicate,
    Line,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
    linear,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, plot

CRATE = "p9-2020-resonance-hopping"
CLASS_COLOR = {"resonant": P.BLUE, "hopping": P.ORANGE, "non_resonant": P.FG}
CLASS_NAME = {"resonant": "stuck in one resonance", "hopping": "hopping between them",
              "non_resonant": "in no resonance"}
CLASS_OPACITY = {"resonant": 0.8, "hopping": 0.75, "non_resonant": 0.3}
TAGGED = ("4:1", "3:1", "5:2", "2:1", "3:2")


class ResonanceHopping2020(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        res = d["simple_resonances"]
        a_lo, a_hi = (float(round(v, -1)) for v in d["a_range_au"])
        walk = d["walk"]
        a_walk = np.array(walk["a_au"])
        t_walk = np.arange(len(a_walk)) * walk["dt_myr"]
        t_end = float(t_walk[-1])

        self.add(paper.scene_header(CRATE))

        # 1. the ladder of Planet Nine resonances
        x0, x1, y0, y1 = -5.6, 4.3, 1.95, 2.65

        def xa(a):
            return x0 + (x1 - x0) * (a - a_lo) / (a_hi - a_lo)

        strip = VGroup(Line([x0, y0, 0], [x1, y0, 0], color=P.MUTED, stroke_width=2))
        for a in np.arange(a_lo, a_hi + 1, 50):
            strip.add(Line([xa(a), y0 - 0.07, 0], [xa(a), y0, 0], color=P.MUTED, stroke_width=2))
            strip.add(layout.label(f"{a:.0f}", font_size=17, color=P.SUBTLE)
                      .move_to([xa(a), y0 - 0.3, 0]))
        strip.add(layout.label("a (AU)", font_size=17).move_to([x0 - 0.75, y0 - 0.3, 0]))
        rungs = VGroup()
        tags = VGroup()
        for r in res:
            x = xa(r["a_au"])
            rungs.add(Line([x, y0, 0], [x, y1, 0], color=P.BLUE, stroke_width=3))
            if r["label"] in TAGGED:
                tags.add(layout.label(r["label"], font_size=17, color=P.BLUE)
                         .move_to([x, y1 + 0.22, 0]))
        p9 = layout.label(f"Planet Nine\nat {d['p9']['a_au']:.0f} AU", font_size=17,
                          color=P.BLUE).next_to([x1, (y0 + y1) / 2, 0], RIGHT, buff=0.35)
        ladder = VGroup(strip, rungs, tags, p9)
        drop = DOWN * 1.7  # centred while it is alone on stage
        ladder.shift(drop)
        self.play(FadeIn(strip), run_time=0.6)
        self.play(Create(rungs, lag_ratio=0.12), FadeIn(tags), FadeIn(p9), run_time=1.6)
        spacing = d["median_simple_spacing_au"]
        cap = layout.say(
            self, f"Planet Nine's resonances are rungs on a ladder, about {spacing:.0f} AU "
                  "apart.", settle=0.3)

        # 2. Neptune's kicks make a random walk
        t = ValueTracker(0.0)
        n = len(a_walk)

        def upto():
            return max(2, int(round(t.get_value() * (n - 1))) + 1)

        w_lo, w_hi = 280.0, 400.0
        pl = plot.Plot([0, t_end], [w_lo, w_hi], np.arange(0, t_end + 0.01, 0.5),
                       np.arange(w_lo, w_hi + 1, 40), "time (million years)", "a (AU)",
                       width=8.4, height=2.4, centre=(-0.3, -0.45))
        guide = VGroup()
        for r in res:
            if w_lo <= r["a_au"] <= w_hi:
                guide.add(pl.hline(r["a_au"], P.BLUE, stroke_width=2))
                guide.add(layout.label(r["label"], font_size=17, color=P.BLUE)
                          .next_to(pl.p(t_end, r["a_au"]), RIGHT, buff=0.12))
        trace = always_redraw(lambda: pl.curve(t_walk[:upto()], a_walk[:upto()], P.GREEN,
                                               stroke_width=2.2))
        dot = always_redraw(lambda: Dot([xa(a_walk[upto() - 1]), (y0 + y1) / 2, 0], radius=0.1,
                                        color=P.GREEN).set_z_index(5))
        head = always_redraw(lambda: Dot(pl.p(t_walk[upto() - 1], a_walk[upto() - 1]),
                                         radius=0.06, color=P.GREEN).set_z_index(5))
        self.play(ladder.animate.shift(-drop), FadeIn(pl), FadeIn(guide), run_time=0.9)
        self.add(trace, head, dot)
        cap = layout.say(self, "Each pass near Neptune nudges an orbit, so it wanders "
                         "across the rungs.", cap, hold=False)
        self.play(t.animate.set_value(0.6), run_time=6.5, rate_func=linear)
        cross = d["kick_crossing_time_myr"]
        cap = layout.say(
            self, f"It covers one rung's spacing in about {cross:.1f} million years.", cap,
            hold=False)
        self.play(t.animate.set_value(1.0), run_time=4.3, rate_func=linear)
        for m in (trace, dot, head):
            m.clear_updaters()

        # 3. who is in a resonance at all
        bins = d["bins"]
        pl3 = plot.Plot([a_lo, a_hi], [0, 1], np.arange(a_lo, a_hi + 1, 50),
                        [0, 0.25, 0.5, 0.75, 1], "semi-major axis a (AU)", "share of orbits",
                        width=7.4, height=4.2, centre=(-2.2, 0.45))
        base = np.zeros(len(bins))
        stacks, rows = {}, {}
        for cls in ("resonant", "hopping", "non_resonant"):
            vals = np.array([b[cls] for b in bins])
            stacks[cls] = VGroup(*[
                pl3.band(b["a_lo"], b["a_hi"], lo, lo + v, CLASS_COLOR[cls],
                         opacity=CLASS_OPACITY[cls])
                for b, lo, v in zip(bins, base, vals) if v > 0])
            base = base + vals
            rows[cls] = VGroup(
                layout.label(f"{100 * d[cls]:.0f}%", font_size=26, color=CLASS_COLOR[cls],
                             weight="BOLD"),
                layout.label(CLASS_NAME[cls], font_size=18, color=CLASS_COLOR[cls]),
            ).arrange(RIGHT, buff=0.2)
        key = VGroup(rows["non_resonant"], rows["hopping"], rows["resonant"])
        key.arrange(DOWN, buff=0.35, aligned_edge=LEFT).move_to([4.4, 0.4, 0])
        self.play(FadeOut(VGroup(ladder, pl, guide, trace, dot, head)),
                  FadeIn(pl3), run_time=0.9)
        cap = layout.say(self, f"Now {d['n_population']:,} simulated orbits. Few are stuck "
                         "in one resonance.", cap, hold=False)
        self.play(FadeIn(stacks["resonant"], lag_ratio=0.2), FadeIn(rows["resonant"]),
                  run_time=1.6)
        self.wait(1.6)
        cap = layout.say(self, "Many more hop between resonances, most of all near "
                         "Planet Nine.", cap, hold=False)
        self.play(FadeIn(stacks["hopping"], lag_ratio=0.2), FadeIn(rows["hopping"]),
                  run_time=1.8)
        self.wait(1.6)
        cap = layout.say(self, f"And {100 * d['non_resonant']:.0f}% are in no resonance "
                         "at all.", cap, hold=False)
        self.play(FadeIn(stacks["non_resonant"], lag_ratio=0.2), FadeIn(rows["non_resonant"]),
                  run_time=1.6)
        self.wait(1.0)
        cap = layout.say(self, "Paper: all three groups stay lined up against "
                         "Planet Nine's orbit.", cap, hold=False)
        self.play(Indicate(key, color=P.TEAL, scale_factor=1.06), run_time=1.6)
        self.wait(1.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Neptune drives the hops; Planet Nine's alignment needs no resonance.",
            settle=1.0)
