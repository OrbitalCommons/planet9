"""Madigan & McCourt (2015) -- the inclination instability.

A flat disk of eccentric orbits is unstable under its own gravity: inclinations
grow exponentially and the disk opens into a cone, with no planet involved. The
price is mass. The scene shows the mechanism (paced by the crate's e-folding
time), then the two computed results: how long an e-fold takes against disk
mass, and how much mass the disk needs before its self-gravity beats the
differential precession forced by the giant planets. Everything plotted is from
anim.json -> papers -> p9-2016-inclination-instability.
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
    Line,
    Scene,
    ValueTracker,
    VGroup,
    VMobject,
    always_redraw,
    linear,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, timing
from p9_manim.plot import Plot

CRATE = "p9-2016-inclination-instability"


def tilted_orbit(a, e, varpi, tilt, elevation, color):
    """An orbit pitched about its own latus rectum by ``tilt`` (aphelion up),
    turned to apsidal direction ``varpi``, seen from ``elevation`` above the
    disk plane."""
    nu = np.linspace(0, 2 * np.pi, 72)
    r = a * (1 - e * e) / (1 + e * np.cos(nu))
    x, y = r * np.cos(nu), r * np.sin(nu)
    # pitch about the y axis of the orbit frame: aphelion (x < 0) rises
    xp, zp = x * np.cos(tilt), -x * np.sin(tilt)
    X = xp * np.cos(varpi) - y * np.sin(varpi)
    Y = xp * np.sin(varpi) + y * np.cos(varpi)
    pts = np.column_stack([X, Y * np.sin(elevation) + zp * np.cos(elevation), np.zeros_like(X)])
    m = VMobject(color=color, stroke_width=1.8)
    m.set_points_as_corners(pts)
    return m.set_stroke(opacity=0.8)


def time_text(myr):
    """A time in Myr as plain words: million years below a billion, else billion."""
    return f"{myr:.0f} million years" if myr < 1000 else f"{myr / 1000:.1f} billion years"


class InclinationInstability2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        fid = d["fiducial"]
        tau = fid["tau_myr"]
        m_lo, m_hi = d["paper_mass_range_earth"]
        age_myr = d["age_myr"]

        self.add(paper.scene_header(CRATE))

        # 1. mechanism: a flat eccentric disk opens into a cone, one e-fold per tau
        centre = np.array([-2.7, -0.55, 0.0])
        elev = np.radians(14)
        varpis = np.linspace(0, 2 * np.pi, 12, endpoint=False)
        i0 = 1.0
        efolds = ValueTracker(0.0)

        def disk():
            tilt = np.radians(i0 * np.exp(efolds.get_value()))
            g = VGroup(*[tilted_orbit(2.25, fid["e"], v, tilt, elev, P.GREEN) for v in varpis])
            return g.shift(centre)

        live = always_redraw(disk)
        sun = orbits.sun(radius=0.1).move_to(centre)
        clock = always_redraw(lambda: VGroup(
            layout.label(f"after {efolds.get_value() * tau:4.0f} million years", font_size=24),
            layout.label(f"tilt {i0 * np.exp(efolds.get_value()):4.1f}°", font_size=24,
                         color=P.ORANGE),
        ).arrange(DOWN, buff=0.2, aligned_edge=LEFT).move_to([2.2, 1.9, 0], aligned_edge=LEFT))
        note = VGroup(
            layout.label(f"disk: {fid['mass_earth']:.0f} Earth masses at {fid['a_au']:.0f} AU",
                         font_size=18),
            layout.label(f"one orbit takes {fid['period_yr']:,.0f} years", font_size=18),
            layout.label(f"the tilt grows {np.e:.1f}-fold (one e-fold)", font_size=18),
            layout.label(f"every {tau:.0f} million years", font_size=18),
        ).arrange(DOWN, buff=0.18, aligned_edge=LEFT).move_to([2.2, 0.2, 0], aligned_edge=LEFT)
        self.play(FadeIn(sun), FadeIn(live), run_time=0.8)
        cap = layout.say(self, "A flat disk of stretched orbits, held only by its own gravity.",
                         settle=0.3)
        cap = layout.say(self, "Every orbit tips the same way. The disk opens into a cone.", cap,
                         hold=False)
        self.play(FadeIn(clock), FadeIn(note), run_time=0.6)
        self.play(efolds.animate.set_value(3.5), run_time=5.0, rate_func=linear)
        self.wait(0.8)

        # 2. computed: the e-folding time against disk mass
        masses = np.array(d["masses_earth"])
        ax = Plot((0.1, 100), (1, 1e5), [0.1, 1, 10, 100], [1, 10, 100, 1000, 1e4, 1e5],
                  "disk mass  (Earth masses)", "time for one e-fold of tilt  (million years)",
                  width=9.0, height=4.3, centre=(0.1, 0.55), x_log=True, y_log=True,
                  y_fmt="{:,.0f}")
        shade = ax.band(m_lo, m_hi, 1, 1e5, P.ORANGE, opacity=0.13)
        shade_lab = layout.label(f"paper: {m_lo:.0f} to {m_hi:.0f} M⊕", font_size=16,
                                 color=P.ORANGE)
        shade_lab.next_to(ax.p(np.sqrt(m_lo * m_hi), 1e5), DOWN, buff=0.12)
        age = ax.hline(age_myr, P.RED, stroke_width=2)
        age_lab = layout.label("age of the Solar System", font_size=16, color=P.RED)
        age_lab.next_to(ax.p(100, age_myr), UP, buff=0.1).align_to(ax.p(100, 1), RIGHT)
        cols = [P.TEAL, P.GREEN, P.PURPLE]
        curves, tags = VGroup(), VGroup()
        for c, col in zip(d["efolding"], cols):
            t = np.array(c["tau_myr"])
            curves.add(ax.curve(masses, t, col))
            tags.add(layout.label(f"{c['a_au']:.0f} AU", font_size=16, color=col)
                     .next_to(ax.p(100, t[-1]), RIGHT, buff=0.12))
        fid_curve = next(c for c in d["efolding"] if c["a_au"] == fid["a_au"])
        log_m, log_t = np.log10(masses), np.log10(fid_curve["tau_myr"])

        def tau_at(m):
            return 10 ** float(np.interp(np.log10(m), log_m, log_t))

        self.play(FadeOut(VGroup(live, sun, clock, note)), FadeOut(cap), FadeIn(ax),
                  run_time=0.9)
        cap = layout.say(self, "How long one e-fold takes depends on the disk's mass.",
                         hold=False)
        self.play(*[Create(c) for c in curves], FadeIn(tags), run_time=1.6)
        self.play(FadeIn(shade), FadeIn(shade_lab), run_time=0.6)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.2)

        m_now = ValueTracker(m_hi)
        rider = always_redraw(lambda: Dot(ax.p(m_now.get_value(), tau_at(m_now.get_value())),
                                          radius=0.09, color=P.GREEN))
        reading = always_redraw(lambda: VGroup(
            layout.label(f"{m_now.get_value():4.1f} Earth masses at {fid['a_au']:.0f} AU",
                         font_size=18, color=P.GREEN),
            layout.label(f"one e-fold: {time_text(tau_at(m_now.get_value()))}", font_size=18,
                         color=P.GREEN),
        ).arrange(DOWN, buff=0.14, aligned_edge=LEFT)
            .move_to(ax.p(0.1, 1) + RIGHT * 0.3 + UP * 0.3, aligned_edge=DOWN + LEFT))
        self.play(FadeIn(rider), FadeIn(reading), run_time=0.5)
        cap = layout.say(self, "A lighter disk tips over more slowly.", cap, hold=False)
        self.play(m_now.animate.set_value(m_lo), run_time=3.0)
        self.play(Create(age), FadeIn(age_lab), run_time=0.7)
        cap = layout.say(
            self, f"At {m_lo:.0f} Earth mass, one e-fold takes "
                  f"{time_text(d['tau_low_mass_myr'])}.", cap, settle=0.5)

        # 3. computed: the mass needed to beat the giant planets
        radii = np.array(d["radii_au"])
        ax2 = Plot((50, 1000), (0.01, 1000), [50, 100, 200, 500, 1000],
                   [0.01, 0.1, 1, 10, 100, 1000], "size of the disk's orbits  (AU)",
                   "disk mass needed  (Earth masses)", width=9.0, height=4.3,
                   centre=(0.0, 0.55), x_log=True, y_log=True)
        shade2 = ax2.band(50, 1000, m_lo, m_hi, P.ORANGE, opacity=0.13)
        shade2_lab = layout.label(f"paper: {m_lo:.0f} to {m_hi:.0f} M⊕", font_size=16,
                                  color=P.ORANGE)
        shade2_lab.next_to(ax2.p(1000, np.sqrt(m_lo * m_hi)), LEFT, buff=0.2)
        crit, ctags = VGroup(), VGroup()
        for c, col in zip(d["critical_mass"], cols):
            m = np.array(c["m_crit_earth"])
            crit.add(ax2.curve(radii, m, col))
            ctags.add(layout.label(f"e = {c['e']:.1f}", font_size=16, color=col)
                      .next_to(ax2.p(1000, m[-1]), RIGHT, buff=0.12))
        unstable = layout.label("above a line: the disk's gravity wins", font_size=17,
                                color=P.GREEN)
        unstable.move_to(ax2.p(1000, 1000) + LEFT * 0.3 + DOWN * 0.3, aligned_edge=UP + RIGHT)
        stable = layout.label("below it: the giant planets shear the disk apart", font_size=17,
                              color=P.RED)
        stable.move_to(ax2.p(50, 0.01) + RIGHT * 0.3 + UP * 0.25, aligned_edge=DOWN + LEFT)
        mark = Dot(ax2.p(fid["a_au"], d["m_crit_fiducial_earth"]), radius=0.09, color=P.GREEN)
        mark_lab = layout.label(
            f"{d['m_crit_fiducial_earth']:.1f} M⊕ at {fid['a_au']:.0f} AU, e = {fid['e']:.1f}",
            font_size=16, color=P.GREEN)
        mark_lab.next_to(unstable, DOWN, buff=0.45).align_to(unstable, RIGHT)
        leader = Line(mark_lab.get_corner(DOWN + LEFT) + DOWN * 0.06 + RIGHT * 0.3,
                      mark.get_center(), color=P.GREEN, stroke_width=1.4)
        leader.set_stroke(opacity=0.7)

        self.play(FadeOut(VGroup(ax, shade, shade_lab, age, age_lab, curves, tags, rider,
                                 reading)), FadeOut(cap), FadeIn(ax2), run_time=0.9)
        cap = layout.say(self, "The giant planets pull the disk's orbits out of step.",
                         hold=False)
        self.play(*[Create(c) for c in crit], FadeIn(ctags), run_time=1.6)
        self.play(FadeIn(stable), run_time=0.5)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.2)
        cap = layout.say(self, "A heavy enough disk holds together and tips anyway.", cap,
                         hold=False)
        self.play(FadeIn(unstable), FadeIn(shade2), FadeIn(shade2_lab), run_time=0.8)
        timing.hold_to_read(self, cap, settle=0.0)
        cap = layout.say(
            self, f"At {fid['a_au']:.0f} AU that takes {d['m_crit_fiducial_earth']:.1f} Earth "
                  "masses.", cap, hold=False)
        self.play(FadeIn(mark, scale=2.0), Create(leader), FadeIn(mark_lab), run_time=0.8)
        timing.hold_to_read(self, cap, settle=0.5)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"No planet needed, but {m_lo:.0f} to {m_hi:.0f} Earth masses must sit at "
                  "hundreds of AU.", settle=1.5)
