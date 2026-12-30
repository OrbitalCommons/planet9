"""Brown & Mathur (2023) -- MOND as an alternative to Planet Nine.

In MOND the Galaxy's own field does not cancel out of the Solar System: it
leaves a quadrupole tide whose axis points at the Galactic centre. Averaged
over an eccentric orbit, that tide favours long axes lying along the
Galactic-centre line, and traps orbits whose axis starts close enough to it.
The scene draws the crate's tidal field, sweeps an orbit's apse through the
crate's orbit-averaged disturbing function, and then puts the ten Brown (2017)
objects against the predicted axis. Data: anim.json -> papers -> p9-2023-mond-efe.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    AnnularSector,
    Arrow,
    Circle,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    GrowArrow,
    LaggedStart,
    Scene,
    Square,
    ValueTracker,
    VGroup,
    always_redraw,
    linear,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, timing
from p9_manim.plot import Plot

CRATE = "p9-2023-mond-efe"


def unit(deg):
    r = np.radians(deg)
    return np.array([np.cos(r), np.sin(r), 0.0])


class MondEfe2023(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        gc = d["gc_lon_deg"]
        lobe = d["lobe_half_width_deg"]

        self.add(paper.scene_header(CRATE))

        # 1. the tide: the crate's EFE quadrupole field in the ecliptic plane
        centre = np.array([-3.7, 0.05, 0.0])
        half = d["field_half_au"]
        s = 2.4 / half
        frame = Square(side_length=2 * half * s, color=P.MUTED, stroke_width=1.2)
        frame.move_to(centre).set_stroke(opacity=0.5)
        arrows = VGroup()
        for f in d["field"]:
            p = centre + s * np.array([f["x_au"], f["y_au"], 0.0])
            v = 0.54 * np.array([f["ax"], f["ay"], 0.0])
            arrows.add(Arrow(p - 0.5 * v, p + 0.5 * v, buff=0, color=P.ORANGE, stroke_width=3.2,
                             max_tip_length_to_length_ratio=0.45, tip_length=0.13))
        sun = orbits.sun(radius=0.06).move_to(centre)
        nep_r = dataio.body("Neptune")["a_au"] * s
        nep = Circle(radius=nep_r, color=P.FG, stroke_width=1.4).move_to(centre)
        scale_lab = layout.label(f"{2 * half:.0f} AU across, seen from above", font_size=16)
        # clear of the arrows on the top row of the field, which overhang the frame
        scale_lab.next_to(frame, UP, buff=0.4)
        gc_start = np.array([-0.75, -0.7, 0.0])
        gc_arrow = Arrow(gc_start, gc_start + unit(gc) * 1.3, buff=0, color=P.PURPLE,
                         stroke_width=3)
        gc_lab = layout.label("to the Galactic centre", font_size=17, color=P.PURPLE)
        gc_lab.next_to(gc_arrow.get_end(), RIGHT, buff=0.2).shift(UP * 0.15)

        facts = VGroup(
            layout.label("MOND: gravity changes below", font_size=19),
            layout.label(f"a₀ = {d['a0_m_s2'] * 1e10:.1f}×10⁻¹⁰ m/s²", font_size=19, color=P.ORANGE),
            layout.label(f"The Sun's pull falls to a₀ at {d['mond_radius_au']:,.0f} AU",
                         font_size=18),
            VGroup(Circle(radius=nep_r, color=P.FG, stroke_width=1.4),
                   layout.label("Neptune's orbit, for scale", font_size=18))
            .arrange(RIGHT, buff=0.18),
            VGroup(Arrow(LEFT * 0.2, RIGHT * 0.2, buff=0, color=P.ORANGE, stroke_width=3.2,
                         max_tip_length_to_length_ratio=0.45, tip_length=0.13),
                   layout.label("the Galaxy's leftover pull", font_size=18, color=P.ORANGE))
            .arrange(RIGHT, buff=0.18),
        ).arrange(DOWN, buff=0.24, aligned_edge=LEFT).move_to([3.3, 1.2, 0])
        self.play(FadeIn(frame), FadeIn(sun), Create(nep), FadeIn(scale_lab), FadeIn(facts[:4]),
                  run_time=0.9)
        cap = layout.say(self, "In MOND the Galaxy's pull does not cancel out near the Sun.",
                         hold=False)
        self.play(LaggedStart(*[GrowArrow(a) for a in arrows], lag_ratio=0.02),
                  FadeIn(facts[4]), run_time=2.4)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.2)
        cap = layout.say(self, "It stretches orbits along the line to the Galactic centre.", cap,
                         hold=False)
        self.play(GrowArrow(gc_arrow), FadeIn(gc_lab), run_time=0.9)
        timing.hold_to_read(self, cap, settle=0.3)

        # 2. averaged over an orbit: which way should the long axis point?
        o = np.array([-4.35, 0.3, 0.0])
        a_s = 1.22
        axis = DashedLine(o - unit(gc) * 2.2, o + unit(gc) * 2.2, color=P.PURPLE, stroke_width=2)
        axis_lab = layout.label("Galactic-centre line", font_size=16, color=P.PURPLE)
        axis_lab.next_to(o + unit(gc) * 2.2, DOWN, buff=0.12)
        sun2 = orbits.sun(radius=0.07).move_to(o)
        varpi = ValueTracker(0.0)
        orbit = always_redraw(lambda: orbits.ellipse_orbit(
            a_s, d["e"], color=P.GREEN, varpi=np.radians(varpi.get_value()),
            stroke_width=2.6).shift(o))
        orbit_lab = layout.label(f"test orbit: a = {d['a_au']:.0f} AU, e = {d['e']:.1f}",
                                 font_size=16, color=P.GREEN)
        orbit_lab.move_to([o[0], 2.85, 0])

        lon = np.array(d["lon_deg"])
        rbar = np.array(d["rbar"])
        bot = float(np.floor(rbar.min() * 10) / 10)
        top = float(np.ceil(rbar.max() * 10) / 10)
        y_ticks = [round(bot + 0.1 * k, 1) for k in range(int(round((top - bot) * 10)) + 1)]
        ax = Plot((0, 360), (bot, top), [0, 90, 180, 270, 360], y_ticks,
                  "direction of the orbit's long axis",
                  "tide energy over one orbit (scaled)", width=6.2, height=3.5,
                  centre=(3.0, 0.35), x_fmt="{:g}°", y_fmt="{:.1f}")
        gc_marks = VGroup(*[ax.vline(x, P.PURPLE) for x in (gc - 180.0, gc)])
        gc_tag = layout.label(f"{gc:.0f}°: Galactic centre", font_size=16, color=P.PURPLE)
        gc_tag.next_to(ax.p(gc, top), UP, buff=0.1)
        anti_tag = layout.label(f"{gc - 180:.0f}°: opposite", font_size=16, color=P.PURPLE)
        anti_tag.next_to(ax.p(gc - 180, top), UP, buff=0.1)

        def energy(v):
            return float(np.interp(v % 360.0, lon, rbar))

        rider = always_redraw(lambda: Dot(ax.p(varpi.get_value() % 360.0,
                                               energy(varpi.get_value())),
                                          radius=0.08, color=P.GREEN))
        curve = ax.curve(lon, rbar, P.ORANGE)

        self.play(FadeOut(VGroup(frame, arrows, sun, nep, gc_arrow, gc_lab, scale_lab, facts)),
                  FadeOut(cap), FadeIn(sun2), FadeIn(axis), FadeIn(axis_lab), FadeIn(orbit),
                  FadeIn(orbit_lab), FadeIn(ax), run_time=0.9)
        cap = layout.say(self, "Turn one stretched orbit all the way round and add up the tide.",
                         hold=False)
        self.play(FadeIn(gc_marks), FadeIn(gc_tag), FadeIn(anti_tag), FadeIn(rider),
                  run_time=0.6)
        trace = always_redraw(lambda: ax.curve(
            lon[lon <= varpi.get_value() + 1e-9], rbar[lon <= varpi.get_value() + 1e-9],
            P.ORANGE))
        self.add(trace)
        self.play(varpi.animate.set_value(360.0), run_time=5.0, rate_func=linear)
        self.remove(trace)
        self.add(curve)

        lobes = VGroup(*[ax.band(c - lobe, c + lobe, bot, top, P.ORANGE, opacity=0.14)
                         for c in (gc - 180.0, gc)])
        cap = layout.say(
            self, f"Within {lobe:.0f}° of that line the tide swings an orbit back. It is "
                  "trapped.", cap, hold=False)
        self.play(FadeIn(lobes), varpi.animate.set_value(360.0 + gc - 180.0 + 35.0),
                  run_time=1.4)
        self.play(varpi.animate.set_value(360.0 + gc - 180.0 - 35.0), run_time=1.6)
        self.play(varpi.animate.set_value(360.0 + gc - 180.0 + 20.0), run_time=1.3)
        self.play(varpi.animate.set_value(360.0 + gc - 180.0), run_time=0.8)
        self.wait(0.4)

        # 3. the test: the ten Brown (2017) objects against the predicted axis
        c3 = np.array([-3.2, 0.3, 0.0])
        R = 2.3
        dial = Circle(radius=R, color=P.SUBTLE, stroke_width=1.4).move_to(c3)
        lobes3 = VGroup(*[
            AnnularSector(inner_radius=0.0, outer_radius=R, angle=np.radians(2 * lobe),
                          start_angle=np.radians(c - lobe), arc_center=c3, color=P.ORANGE,
                          fill_opacity=0.14, stroke_width=0)
            for c in (gc - 180.0, gc)])
        gc_line = DashedLine(c3 - unit(gc) * R, c3 + unit(gc) * R, color=P.PURPLE,
                             stroke_width=2)
        lon_ticks = VGroup(*[layout.label(f"{x}°", font_size=16, color=P.SUBTLE)
                             .move_to(c3 + unit(x) * (R + 0.34)) for x in (0, 90, 180)])
        gc_tag3 = layout.label("Galactic centre", font_size=16, color=P.PURPLE)
        gc_tag3.move_to(c3 + unit(gc) * (R + 0.3))
        trap_tag = layout.label("the trap", font_size=16, color=P.ORANGE)
        trap_tag.move_to(c3 + unit(gc + 0.6 * lobe) * R * 0.6)
        objs = d["objects"]
        amax = max(ob["a_au"] for ob in objs)
        arrows3 = VGroup()
        for ob in objs:
            length = R * (0.55 + 0.4 * ob["a_au"] / amax)
            col = P.GREEN if ob["in_lobe"] else P.RED
            arrows3.add(Arrow(c3, c3 + unit(ob["varpi_deg"]) * length, buff=0, color=col,
                              stroke_width=2.8, max_tip_length_to_length_ratio=0.08))
        sun3 = orbits.sun(radius=0.08).move_to(c3)

        n_in, n_all = d["n_in_lobe"], d["n_objects"]
        chance = 100 * d["lobe_chance_fraction"]
        stats = VGroup(
            layout.label(f"{layout.count_word(n_all)} distant objects (Brown 2017)",
                         font_size=20, weight="BOLD"),
            layout.label("each arrow: where a perihelion points", font_size=18),
            layout.label(f"inside the trap: {n_in} of {n_all}", font_size=20, color=P.GREEN),
            layout.label(f"outside it: {n_all - n_in}", font_size=20, color=P.RED),
            layout.label(f"random directions: {chance:.0f}% inside", font_size=18),
            layout.label(f"mean angle from the line: {d['mean_line_sep_deg']:.0f}°",
                         font_size=20, color=P.GREEN),
            layout.label(f"random directions: {d['random_line_sep_deg']:.0f}°", font_size=18),
        ).arrange(DOWN, buff=0.24, aligned_edge=LEFT).move_to([3.4, 0.5, 0])

        self.play(FadeOut(VGroup(sun2, axis, axis_lab, orbit, orbit_lab, ax, curve, gc_marks,
                                 gc_tag, anti_tag, rider, lobes)), FadeOut(cap),
                  FadeIn(dial), FadeIn(lon_ticks), FadeIn(gc_line), FadeIn(gc_tag3),
                  FadeIn(lobes3), FadeIn(trap_tag), FadeIn(sun3), run_time=0.9)
        cap = layout.say(self, "So MOND predicts long axes near the Galactic-centre line.",
                         settle=0.2)
        cap = layout.say(self, f"{n_in} of the {n_all} observed orbits point inside the trap.",
                         cap, hold=False)
        self.play(LaggedStart(*[GrowArrow(a) for a in arrows3], lag_ratio=0.12),
                  FadeIn(stats[:2]), run_time=2.2)
        self.play(FadeIn(stats[2:4]), run_time=0.6)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.0)
        cap = layout.say(self, f"But the trap is wide. Random directions would put "
                         f"{chance:.0f}% inside.", cap, hold=False)
        self.play(FadeIn(stats[4]), run_time=0.6)
        self.play(FadeIn(stats[5:]), run_time=0.6)
        timing.hold_to_read(self, cap, settle=0.5, extra=-0.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"A testable axis. So far {n_in} of {n_all} orbits fit, and chance alone "
                  f"gives {chance:.0f}%.", settle=1.5)
