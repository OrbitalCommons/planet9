"""Köhne & Batygin (2020) -- retrograde Jupiter Trojans and high-inclination TNOs.

Asteroid 514107 Ka'epaoka'awela shares Jupiter's orbit but travels it
backwards. Köhne & Batygin run its clones back in time and find them on steeply
tilted orbits beyond Neptune, in the reservoir of high-inclination objects that Planet
Nine feeds. The reproduction crate (p9-2020-secular-octupole) does not
integrate the clones; it computes the octupole-order secular Hamiltonian
through which an eccentric Planet Nine reshapes distant orbits, and that phase
portrait is what the last beat shows (anim.json -> papers ->
p9-2020-secular-octupole). The Trojan's orbit is the published one; the clone
result (inclination range and backward span) is the paper's, read from the
export's published_clone_* keys and labelled as such.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Arc,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    Line,
    MoveAlongPath,
    Scene,
    ValueTracker,
    VGroup,
    VMobject,
    always_redraw,
    linear,
    smooth,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, plot

CRATE = "p9-2020-secular-octupole"


def dial(centre, radius, color=P.MUTED):
    """A 0-180° inclination dial: prograde on the right, retrograde on the left."""
    arc = Arc(radius=radius, start_angle=0, angle=np.pi, color=color, stroke_width=2)
    arc.shift(centre)
    ticks = VGroup()
    for deg in (0, 45, 90, 135, 180):
        th = np.deg2rad(deg)
        u = np.array([np.cos(th), np.sin(th), 0.0])
        ticks.add(Line(centre + 0.93 * radius * u, centre + 1.07 * radius * u,
                       color=color, stroke_width=2))
        ticks.add(layout.label(f"{deg}°", font_size=17, color=P.SUBTLE)
                  .move_to(centre + 1.2 * radius * u))
    base = Line(centre + LEFT * radius, centre + RIGHT * radius, color=color, stroke_width=1)
    return VGroup(arc, ticks, base)


def needle(centre, radius, deg, color):
    th = np.deg2rad(deg)
    tip = centre + radius * np.array([np.cos(th), np.sin(th), 0.0])
    return VGroup(Line(centre, tip, color=color, stroke_width=5), Dot(tip, radius=0.07, color=color))


def path(pl, xs, ys, color, stroke_width, closed=False):
    m = VMobject(color=color, stroke_width=stroke_width)
    m.set_points_as_corners([pl.p(x, y) for x, y in zip(xs, ys)])
    if closed:
        m.add_line_to(m.get_start())
    return m


class SecularOctupole2020(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        tro = d["trojan"]
        e_jup = dataio.body("Jupiter")["e"]
        self.add(paper.scene_header(CRATE))

        # 1. a Trojan going the wrong way round
        scale = 2.3 / tro["jupiter_a_au"]
        lift = UP * 0.2 + LEFT * 0.4
        sun = orbits.sun(radius=0.13)
        jup_orbit = orbits.ellipse_orbit(tro["jupiter_a_au"] * scale, e_jup, color=P.FG,
                                         stroke_width=2.5, varpi=0.3)
        tro_orbit = orbits.ellipse_orbit(tro["a_au"] * scale, tro["e"], color=P.GREEN,
                                         stroke_width=2.5, varpi=np.deg2rad(200))
        VGroup(sun, jup_orbit, tro_orbit).shift(lift)
        phase = ValueTracker(0.0)

        def body(a_au, e, varpi, sign, m0, color, r):
            def build():
                nu = orbits.nu_from_mean_anomaly(e, m0 + sign * phase.get_value())
                return Dot(orbits.orbit_point(a_au * scale, e, nu, varpi) + lift,
                           radius=r, color=color).set_z_index(4)
            return always_redraw(build)

        jup = body(tro["jupiter_a_au"], e_jup, 0.3, 1.0, 0.0, P.FG, 0.13)
        kae = body(tro["a_au"], tro["e"], np.deg2rad(200), -1.0, 2.2, P.GREEN, 0.09)
        jl = VGroup(
            layout.label("Jupiter", font_size=20, color=P.FG, weight="BOLD"),
            layout.label(f"a = {tro['jupiter_a_au']:.1f} AU", font_size=18, color=P.FG),
            layout.label("↺ forwards", font_size=20, color=P.FG),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to([4.3, 1.1, 0])
        kl = VGroup(
            layout.label(tro["name"], font_size=20, color=P.GREEN, weight="BOLD"),
            layout.label(f"a = {tro['a_au']:.1f} AU", font_size=18, color=P.GREEN),
            layout.label("↻ backwards", font_size=20, color=P.GREEN),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to([-5.4, -0.9, 0])
        self.play(FadeIn(sun), Create(jup_orbit), Create(tro_orbit), run_time=1.0)
        self.add(jup, kae)
        self.play(FadeIn(jl), FadeIn(kl), run_time=0.6)
        cap = layout.say(self, "This asteroid shares Jupiter's orbit but circles the Sun "
                         "backwards.", hold=False)
        self.play(phase.animate.set_value(1.6 * np.pi), run_time=5.0, rate_func=linear)
        for m in (jup, kae):
            m.clear_updaters()

        # 2. where it came from: the paper's backward integration
        c = np.array([-2.8, -1.7, 0.0])
        r = 2.7
        dl = dial(c, r)
        i_now = tro["i_deg"]
        now = needle(c, r * 0.95, i_now, P.GREEN)
        th_now = np.deg2rad(i_now)
        now_l = layout.label(f"today {i_now:.0f}°", font_size=18, color=P.GREEN)
        now_l.next_to(c + 1.05 * r * np.array([np.cos(th_now), np.sin(th_now), 0]), LEFT,
                      buff=0.15)
        pro = layout.label("forwards", font_size=17, color=P.SUBTLE)
        pro.move_to(c + [r * 0.6, -0.3, 0])
        ret = layout.label("backwards", font_size=17, color=P.SUBTLE)
        ret.move_to(c + [-r * 0.6, -0.3, 0])
        dial_t = layout.label("tilt of the orbit", font_size=19).move_to(c + [0, r + 1.05, 0])
        self.play(FadeOut(VGroup(sun, jup_orbit, tro_orbit, jup, kae, jl, kl)),
                  Create(dl), FadeIn(pro), FadeIn(ret), FadeIn(dial_t), run_time=1.0)
        self.play(Create(now), FadeIn(now_l), run_time=0.7)
        cap = layout.say(self, f"Its orbit is tilted {i_now:.0f}°: almost upside down.", cap,
                         settle=0.3)
        i_lo, i_hi = d["published_clone_inclination_range_deg"]
        span = d["published_clone_backward_span_myr"]
        incl = ValueTracker(i_now)
        past = always_redraw(lambda: needle(c, r * 0.95, incl.get_value(), P.ORANGE))
        # the part of the paper's range the needle has swept so far
        swept = always_redraw(lambda: Arc(
            radius=r * 0.95, start_angle=np.deg2rad(min(incl.get_value(), i_hi)),
            angle=np.deg2rad(i_hi - min(incl.get_value(), i_hi)), color=P.ORANGE,
            stroke_width=10, stroke_opacity=0.6).shift(c))
        past_l = VGroup(
            layout.label(f"paper: {span:.0f} million years", font_size=20, color=P.ORANGE),
            layout.label(f"back, tilted {i_lo:.0f}° to {i_hi:.0f}°,", font_size=20,
                         color=P.ORANGE),
            layout.label("far beyond Neptune", font_size=20, color=P.ORANGE),
        ).arrange(DOWN, buff=0.14, aligned_edge=LEFT).move_to([2.9, 0.1, 0])
        self.add(swept, past)
        cap = layout.say(self, f"Paper: {span:.0f} million years back, its copies are tilted "
                         f"{i_lo:.0f}° to {i_hi:.0f}°.", cap, hold=False)
        self.play(incl.animate.set_value(i_lo), FadeIn(past_l), run_time=3.2,
                  rate_func=smooth)
        for m in (past, swept):
            m.clear_updaters()
        self.wait(1.2)
        cap = layout.say(self, "Planet Nine is predicted to fill that region with "
                         "steep orbits.", cap, settle=0.4)

        # 3. the lever Planet Nine pulls: the octupole
        start = d["start"]
        a0 = d["a_prototype_au"]
        pl = plot.Plot([-180, 180], [0, 1], [-180, -90, 0, 90, 180], [0, 0.25, 0.5, 0.75, 1],
                       "angle between the orbit's long axis and Planet Nine's (deg)",
                       "eccentricity e", width=7.6, height=4.3, centre=(-1.7, 0.5))
        quad = pl.hline(start["e"], P.SUBTLE, stroke_width=3)
        side = VGroup(
            layout.label(f"an orbit at {a0:.0f} AU", font_size=18),
            layout.label(f"Planet Nine: {d['p9']['mass_earth']:.0f} M⊕,", font_size=18,
                         color=P.BLUE),
            layout.label(f"a = {d['p9']['a_au']:.0f} AU, e = {d['p9']['e']:.1f}", font_size=18,
                         color=P.BLUE),
        ).arrange(DOWN, buff=0.14, aligned_edge=LEFT).move_to([4.7, 2.0, 0])
        self.play(FadeOut(VGroup(dl, now, now_l, pro, ret, dial_t, past, swept, past_l)),
                  FadeIn(pl), FadeIn(side), run_time=1.0)
        dot = Dot(pl.p(-180, start["e"]), radius=0.09, color=P.GREEN).set_z_index(5)
        self.play(Create(quad), FadeIn(dot), run_time=0.6)
        cap = layout.say(self, "How does it reshape an orbit? Its steady pull alone "
                         "leaves e fixed.", cap, hold=False)
        self.play(dot.animate.move_to(pl.p(180, start["e"])), run_time=4.0, rate_func=linear)

        curves = VGroup()
        lib = None
        for cv in d["curves"]:
            if not cv["e"]:
                continue
            is_start = abs(cv["e0"] - start["e"]) < 1e-9
            closed = cv["motion"] == "libration"
            m = path(pl, cv["dvarpi_deg"], cv["e"], P.ORANGE if closed else P.SUBTLE,
                     3.5 if is_start else 1.6, closed=closed)
            if not is_start:
                m.set_stroke(opacity=0.55)
            curves.add(m)
            if is_start:
                lib = m
        cap = layout.say(self, "Planet Nine's orbit is lopsided, and that bends the paths "
                         "into loops.", cap, hold=False)
        self.play(FadeOut(dot), quad.animate.set_opacity(0.3), Create(curves, lag_ratio=0.1),
                  run_time=2.4)
        dot.move_to(lib.get_start())
        self.play(FadeIn(dot), run_time=0.3)
        self.play(MoveAlongPath(dot, lib), run_time=3.2, rate_func=linear)
        loop_e = next(cv["e"] for cv in d["curves"] if abs(cv["e0"] - start["e"]) < 1e-9)
        e_lo, e_hi = min(loop_e), max(loop_e)
        res = VGroup(
            layout.label("on the bright loop:", font_size=18, color=P.ORANGE),
            layout.label(f"axis held within ±{d['libration_max_deg']:.0f}°", font_size=18,
                         color=P.ORANGE),
            layout.label(f"e swings {e_lo:.2f} → {e_hi:.2f}", font_size=18, color=P.ORANGE),
            layout.label(f"perihelion {a0 * (1 - e_lo):.0f} → {a0 * (1 - e_hi):.0f} AU",
                         font_size=18, color=P.ORANGE),
        ).arrange(DOWN, buff=0.14, aligned_edge=LEFT).move_to([4.7, -0.2, 0])
        self.play(FadeIn(res), run_time=0.5)
        cap = layout.say(self, "A looping orbit stays lined up with Planet Nine and "
                         "dives toward the Sun.", cap, hold=False)
        self.play(MoveAlongPath(dot, lib), run_time=4.6, rate_func=linear)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Planet Nine reshapes distant orbits; the Trojan traces back to them.",
            settle=1.0)
