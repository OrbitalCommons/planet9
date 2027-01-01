"""Huang & Gladman (2023) -- primordial orbital alignment of sednoids.

The three sednoids are too far out for Neptune to kick, so the only thing that
has happened to their orbits is a slow, steady turning of the apsidal line
forced by the four giant planets, faster for nearer orbits. Run that clock
backwards and today's modest bunching becomes a tight alignment once, about
4.5 Gyr ago. The scene rewinds the crate's precession tracks for Sedna,
2012 VP113 and 2015 TG387 while the alignment statistic is traced, then shows
how special that epoch is and compares a less-detached sample.
Data: anim.json -> papers -> p9-2024-primordial-alignment.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Arrow,
    Circle,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    Line,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
    smooth,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper
from p9_manim.plot import Plot

CRATE = "p9-2024-primordial-alignment"

SHORT = {
    "Sedna": "Sedna",
    "Alicanto (2012 VP113)": "2012 VP113",
    "Leleakuhonua (2015 TG387)": "2015 TG387",
}


def unit(deg):
    r = np.radians(deg)
    return np.array([np.cos(r), np.sin(r), 0.0])


def interp_angle(t, ts, degs):
    """Angle track sampled at ``ts`` (unwrapped), evaluated at ``t``."""
    un = np.degrees(np.unwrap(np.radians(degs)))
    return float(np.interp(t, ts, un)) % 360.0


class PrimordialAlignment2024(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        ts = np.array(d["tau_gyr"])
        rbar = np.array(d["r_bar"])
        objs = d["objects"]
        n_word = layout.count_word(len(objs))
        best = d["best_epoch_gyr"]
        pub = d["published_epoch_gyr"]

        self.add(paper.scene_header(CRATE))

        # the clock: perihelion directions as hands on a dial. The nearer the
        # orbit, the shorter its hand.
        c = np.array([-4.0, 0.5, 0.0])
        R = 2.1
        dial = Circle(radius=R, color=P.MUTED, stroke_width=1.3).move_to(c)
        marks = VGroup(*[layout.label(f"{x}°", font_size=16, color=P.SUBTLE)
                         .move_to(c + unit(x) * (R + 0.32)) for x in (0, 90, 180, 270)])
        sun = orbits.sun(radius=0.08).move_to(c)
        order = np.argsort(np.argsort([o["a_au"] for o in objs]))
        lengths = [0.95 + 0.5 * int(r) for r in order]
        tau = ValueTracker(0.0)

        def hand(k):
            ang = interp_angle(tau.get_value(), ts, objs[k]["varpi_track_deg"])
            return Arrow(c, c + unit(ang) * lengths[k], buff=0, color=P.GREEN, stroke_width=3.2,
                         max_tip_length_to_length_ratio=0.1)

        hands = VGroup(*[always_redraw(lambda k=k: hand(k)) for k in range(len(objs))])
        # names sit on the hands only while the clock is stopped at today: once
        # the hands turn they cross, and the names would overprint. Each name
        # goes beyond its tip, except the shortest hand's, which goes beside it.
        names = VGroup()
        for k, o in enumerate(objs):
            ang = o["varpi_track_deg"][0]
            out = unit(ang - 90) if order[k] == 0 else unit(ang)
            lab = layout.label(SHORT[o["name"]], font_size=16, color=P.GREEN)
            lab.move_to(c + unit(ang) * lengths[k] + out * (
                0.14 + lab.width / 2 * abs(out[0]) + lab.height / 2 * abs(out[1])))
            names.add(lab)
        clock = always_redraw(lambda: layout.label(
            "today" if tau.get_value() < 0.005 else f"{tau.get_value():.2f} billion years ago",
            font_size=20, color=P.FG).move_to(c + DOWN * (R + 0.85)))

        self.play(FadeIn(dial), FadeIn(marks), FadeIn(sun), FadeIn(hands), FadeIn(names),
                  FadeIn(clock), run_time=1.0)
        cap = layout.say(self, f"{layout.count_word(len(objs), capital=True)} sednoids today: "
                               "each arrow points to its perihelion")

        # how fast each hand turns: one row per object, a bar as long as its hand
        rows = VGroup()
        for k in np.argsort([o["a_au"] for o in objs]):
            o = objs[k]
            rows.add(VGroup(
                Line(np.zeros(3), RIGHT * lengths[k], color=P.GREEN, stroke_width=3.2),
                layout.label(f"{SHORT[o['name']]}: one turn in {o['period_gyr']:.1f} Gyr",
                             font_size=20, color=P.GREEN),
            ).arrange(RIGHT, buff=0.25))
        rows.arrange(DOWN, buff=0.42, aligned_edge=RIGHT)
        rates = VGroup(
            layout.label("how long the planets take to turn each orbit", font_size=20),
            rows,
        ).arrange(DOWN, buff=0.5).move_to([3.2, 0.6, 0])
        self.play(FadeIn(rates[0]), run_time=0.4)
        for row in rows:
            self.play(Create(row[0]), FadeIn(row[1]), run_time=0.5)
        cap = layout.say(self, "The giant planets slowly turn each orbit, nearer ones faster", cap)

        # rewind: hands turn back while the alignment is traced
        plot = Plot((0, 5), (0, 1), [0, 1, 2, 3, 4, 5], [0, 0.25, 0.5, 0.75, 1],
                    "billions of years ago", "alignment R̄  (1 = all aligned)",
                    width=6.0, height=3.6, centre=(3.25, 0.6))

        def traced():
            m = ts <= tau.get_value() + 1e-9
            if m.sum() < 2:
                return VGroup()
            return plot.curve(ts[m], rbar[m], P.GREEN)

        trace = always_redraw(traced)
        rider = always_redraw(lambda: Dot(
            plot.p(tau.get_value(), float(np.interp(tau.get_value(), ts, rbar))),
            radius=0.07, color=P.GREEN))
        self.play(FadeOut(rates), FadeOut(names), run_time=0.4)
        self.play(FadeIn(plot), FadeIn(rider), run_time=0.6)
        self.add(trace)
        cap = layout.say(self, "Run the clock backwards and track how well they line up", cap,
                         hold=False)
        self.play(tau.animate.set_value(best), run_time=8.0, rate_func=smooth)
        cap = layout.say(self, f"{best:.2f} billion years ago all {n_word} point the same way",
                         cap)
        pub_dir = DashedLine(c, c + unit(d["published_varpi_deg"]) * R, color=P.FG,
                             stroke_width=2.0)
        self.play(Create(pub_dir), run_time=0.6)
        cap = layout.say(
            self, f"They meet at {d['best_varpi_deg']:.0f}°. The paper finds "
            f"{d['published_varpi_deg']:.0f}°, the dashed line.", cap)

        # how special that moment is
        self.play(tau.animate.set_value(ts[-1]), run_time=1.2)
        self.remove(trace)
        full = plot.curve(ts, rbar, P.GREEN)
        self.add(full)
        thr = d["tight_r_bar"]
        tight = plot.hline(thr, P.ORANGE, stroke_width=2.0)
        tight_lab = layout.label(f"tight: R̄ above {thr:.2f}", font_size=16, color=P.ORANGE)
        tight_lab.next_to(plot.p(2.6, thr), DOWN, buff=0.1)
        pub_line = plot.vline(pub, P.FG, stroke_width=2.0)
        pub_tag = layout.label(f"paper: {pub:.1f}", font_size=16, color=P.FG)
        pub_tag.next_to(plot.p(pub, 1), UP, buff=0.1)
        self.play(Create(tight), FadeIn(tight_lab), Create(pub_line), FadeIn(pub_tag),
                  tau.animate.set_value(best), run_time=1.2)
        cap = layout.say(
            self, f"That tight only {100 * d['fraction_tight']:.0f}% of the time, "
            "and only at the Solar System's birth", cap, hold=False)

        # contrast: a less-detached sample never re-aligns
        b = d["brown2017"]
        other = plot.curve(ts, b["r_bar"], P.SUBTLE, stroke_width=2.4)
        other_lab = layout.label(f"Brown's {b['n']} objects", font_size=16, color=P.SUBTLE)
        other_lab.move_to(plot.p(2.75, 0.76))
        self.wait(2.6)
        cap = layout.say(self, f"Brown's {b['n']} objects, which Neptune still stirs, "
                         "never line up like that", cap, hold=False)
        self.play(Create(other), FadeIn(other_lab), run_time=3.5)
        self.wait(0.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"The {n_word} sednoids lined up only once, {best:.2f} billion years ago.",
            settle=1.2)
