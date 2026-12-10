"""Gomes, Deienno & Morbidelli (2016) -- the planetary plane tilts, the Sun stays.

In this paper the Sun's spin axis is the fixed reference. The giant planets'
invariant plane precesses about the total angular momentum of the Solar System,
Planet Nine included, and so walks away from the solar equator. The paper maps
the tilt reached after 4.5 Gyr onto the planet's mass, semi-major axis,
eccentricity and inclination, and reads off which orbits give the observed 5.9
degrees.

Everything drawn comes from anim.json -> papers -> p9-2016-obliquity-gomes: the
track of the planetary-plane pole, the tilt against eccentricity, and the
eccentricity at which the tilt reaches the target; the paper's eccentricities
appear as labelled comparisons.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Circle,
    Create,
    DashedVMobject,
    Dot,
    FadeIn,
    FadeOut,
    Line,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, widgets
from p9_manim.plot import Plot

CRATE = "p9-2016-obliquity-gomes"

DEG = 0.42  # scene units per degree on the pole plot
ORIGIN = np.array([-2.2, 0.15, 0.0])


def pole(x_deg, y_deg):
    return ORIGIN + DEG * np.array([x_deg, y_deg, 0.0])


def pole_track(case, color):
    """The cone the planetary-plane pole walks around, the part walked in
    4.5 Gyr, and where the pole is today -- all relative to the Sun's spin axis,
    which sits where the pole started."""
    r = case["forced_inclination_deg"]
    pts = [pole(x - r, y) for x, y in case["pole_track_deg"]]
    cone = DashedVMobject(
        Circle(radius=r * DEG, color=color, stroke_width=1.6).move_to(pole(-r, 0)),
        num_dashes=48)
    cone.set_stroke(opacity=0.55)
    walked = widgets.curve(_Identity(), [p[0] for p in pts], [p[1] for p in pts],
                           color=color, stroke_width=4.5)
    axis = Dot(pole(-r, 0), radius=0.07, color=color)
    return cone, walked, axis, pts


def walker(pts, t_gyr, tilt_deg, color, slot):
    """A pole that walks the track as ``clock`` runs over the age of the Solar
    System, the chord from the Sun's spin axis to it (the tilt, to scale) and a
    live readout of that tilt, written where ``slot`` sits."""
    clock = ValueTracker(0.0)

    def k():
        return min(int(round(clock.get_value())), len(pts) - 1)

    tip = always_redraw(lambda: Dot(pts[k()], radius=0.1, color=color).set_z_index(5))
    chord = always_redraw(lambda: Line(pole(0, 0), pts[k()], color=P.FG, stroke_width=2.4))

    def readout():
        lab = layout.label(f"after {t_gyr[k()]:.1f} Gyr:  tilt {tilt_deg[k()]:.1f}°",
                           font_size=18, color=color, weight="BOLD")
        return lab.move_to(slot.get_left(), aligned_edge=LEFT)

    return clock, tip, chord, always_redraw(readout)


class _Identity:
    """Stands in for an Axes when the points are already scene coordinates."""

    @staticmethod
    def c2p(x, y):
        return np.array([x, y, 0.0])


class ObliquityGomes2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        nominal, solved = d["nominal"], d["solved"]
        target = d["target_tilt_deg"]

        self.add(paper.scene_header(CRATE))

        # 1. the pole of the planets' plane walks away from the Sun's spin axis
        spin = Dot(pole(0, 0), radius=0.1, color=P.SUN).set_z_index(5)
        spin_lab = layout.label("Sun's spin axis\n(stays put)", font_size=16, color=P.SUN,
                                line_spacing=0.9)
        spin_lab.next_to(spin, RIGHT, buff=0.15)
        ring = DashedVMobject(Circle(radius=target * DEG, color=P.GREEN, stroke_width=2.2)
                              .move_to(pole(0, 0)), num_dashes=60)
        ring_lab = layout.label(f"observed tilt  {target:.1f}°", font_size=16, color=P.GREEN)
        ring_lab.next_to(pole(0, target), UP, buff=0.08)

        self.play(FadeIn(spin), FadeIn(spin_lab), Create(ring), FadeIn(ring_lab), run_time=1.2)
        cap = layout.say(self, "Look down the Sun's spin axis. Where does the planets' pole point?",
                         hold=False)
        self.wait(1.6)

        def notes(case, color, title):
            """Title, orbit and lap time; the last row is the slot the live tilt
            readout is written into."""
            g = VGroup(
                layout.label(title, font_size=18, color=color, weight="BOLD"),
                layout.label(
                    f"{case['mass_earth']:.0f} M⊕, {case['a_au']:.0f} AU, "
                    f"e = {case['e']:.2f}, inclined {case['i9_deg']:.0f}°",
                    font_size=16, color=color),
                layout.label(f"one lap takes  {case['precession_period_gyr']:.0f} Gyr",
                             font_size=16),
                layout.label(f"after {d['age_gyr']:.1f} Gyr:  tilt 0.0°", font_size=18,
                             weight="BOLD").set_opacity(0),
            ).arrange(DOWN, buff=0.15, aligned_edge=LEFT)
            return g

        cone, walked, axis, pts = pole_track(nominal, P.BLUE)
        n1 = notes(nominal, P.BLUE, "Batygin & Brown's planet")
        n1.move_to([1.5, 1.75, 0], aligned_edge=LEFT)
        clock, tip, chord, live = walker(pts, nominal["t_gyr"], nominal["tilt_deg"], P.BLUE,
                                         n1[3])
        pivot_lab = layout.label("pivot", font_size=16, color=P.BLUE)
        pivot_lab.next_to(axis, DOWN, buff=0.15)
        self.play(Create(cone), FadeIn(axis), FadeIn(pivot_lab), run_time=1.4)
        self.play(FadeIn(n1[:3], lag_ratio=0.3), run_time=1.0)
        cap = layout.say(self, "Planet Nine makes that pole circle a pivot, away from the Sun.",
                         cap, hold=False)
        self.add(chord, tip, live)
        self.play(Create(walked), clock.animate.set_value(len(pts) - 1), rate_func=lambda s: s,
                  run_time=3.5)
        cap = layout.say(
            self, f"In {d['age_gyr']:.1f} Gyr Batygin and Brown's planet tilts it only "
                  f"{nominal['tilt_today_deg']:.1f}°.", cap)

        cone2, walked2, axis2, pts2 = pole_track(solved, P.ORANGE)
        n2 = notes(solved, P.ORANGE, "A more eccentric orbit")
        n2.next_to(n1, DOWN, buff=0.45, aligned_edge=LEFT)
        clock2, tip2, chord2, live2 = walker(pts2, solved["t_gyr"], solved["tilt_deg"], P.ORANGE,
                                             n2[3])
        self.play(Create(cone2), FadeIn(axis2), FadeIn(n2[:3]), FadeOut(chord),
                  FadeOut(pivot_lab), run_time=1.0)
        cap = layout.say(self, "A more eccentric orbit circles faster and reaches the observed tilt.",
                         cap, hold=False)
        self.add(chord2, tip2, live2)
        self.play(Create(walked2), clock2.animate.set_value(len(pts2) - 1),
                  rate_func=lambda s: s, run_time=3.5)
        self.wait(1.5)

        # 2. which eccentricity gives the tilt
        top = 9.0
        ax = Plot((0, 0.9), (0, top), [0, 0.2, 0.4, 0.6, 0.8], range(0, int(top) + 1, 2),
                  "eccentricity of Planet Nine", f"tilt after {d['age_gyr']:.1f} Gyr",
                  width=9.6, height=4.1, centre=(0.2, 0.6), y_fmt="{:g}°")
        goal = ax.hline(target, P.GREEN, stroke_width=2.5)
        goal_lab = layout.label(f"observed  {target:.1f}°", font_size=16, color=P.GREEN)
        goal_lab.next_to(ax.p(0, target), DOWN, buff=0.1, aligned_edge=LEFT).shift(RIGHT * 0.2)

        curves, names, marks, legend = VGroup(), VGroup(), VGroup(), VGroup()
        for scan, color, side in zip(d["eccentricity_scans"], (P.TEAL, P.ORANGE), (UP, DOWN)):
            curves.add(ax.curve(scan["e"], np.minimum(scan["tilt_deg"], top), color,
                                stroke_width=3.2))
            names.add(layout.label(f"{scan['a_au']:.0f} AU", font_size=16, color=color)
                      .next_to(ax.p(scan["e"][0], scan["tilt_deg"][0]), side, buff=0.12,
                               aligned_edge=LEFT).shift(RIGHT * 0.2))
            marks.add(VGroup(
                ax.vline(scan["published_required_e"], P.FG, y_to=target),
                Dot(ax.p(scan["required_e"], target), radius=0.09, color=color).set_z_index(4)))
            legend.add(layout.label(
                f"{scan['a_au']:.0f} AU needs e = {scan['required_e']:.2f}   "
                f"(paper: {scan['published_required_e']:.2f})", font_size=16, color=color))
        legend.arrange(DOWN, buff=0.15, aligned_edge=LEFT)
        legend.move_to(ax.p(0, top), aligned_edge=LEFT).shift(RIGHT * 0.25 + DOWN * 0.45)
        bb = Dot(ax.p(nominal["e"], nominal["tilt_today_deg"]), radius=0.09,
                 color=P.BLUE).set_z_index(4)
        bb_lab = layout.label("Batygin & Brown", font_size=16, color=P.BLUE)
        bb_lab.next_to(bb, DOWN, buff=0.3)

        self.play(FadeOut(VGroup(spin, spin_lab, ring, ring_lab, cone, walked, axis, tip,
                                 cone2, walked2, axis2, tip2, chord2, live, live2, n1, n2)),
                  FadeOut(cap), FadeIn(ax), FadeIn(goal), FadeIn(goal_lab), run_time=0.9)
        cap = layout.say(
            self, f"Now scan the eccentricity of a {nominal['mass_earth']:.0f} M⊕ planet "
                  f"inclined {nominal['i9_deg']:.0f}°.", hold=False)
        self.play(Create(curves), FadeIn(names), run_time=2.0)
        self.play(FadeIn(bb), FadeIn(bb_lab), run_time=0.5)
        self.wait(0.8)

        # slide Batygin & Brown's orbit up its curve until the tilt fits
        wide = next(s for s in d["eccentricity_scans"] if s["a_au"] == nominal["a_au"])
        k_wide = d["eccentricity_scans"].index(wide)
        ecc = ValueTracker(nominal["e"])

        def tilt_at():
            return float(np.interp(ecc.get_value(), wide["e"], wide["tilt_deg"]))

        bead = always_redraw(lambda: Dot(ax.p(ecc.get_value(), tilt_at()), radius=0.1,
                                         color=P.FG).set_z_index(6))
        live3 = always_redraw(lambda: layout.label(
            f"e = {ecc.get_value():.2f}:  tilt {tilt_at():.1f}°", font_size=18, color=P.ORANGE,
            weight="BOLD").move_to(ax.p(0.3, 0.8), aligned_edge=LEFT))
        cap = layout.say(self, "Raise the eccentricity until the tilt fits.", cap, hold=False)
        self.add(bead, live3)
        self.play(ecc.animate.set_value(wide["required_e"]), run_time=2.5)
        self.play(FadeOut(bead), FadeIn(marks[k_wide]), FadeIn(legend[k_wide]), run_time=0.6)
        self.play(FadeIn(marks[1 - k_wide]), FadeIn(legend[1 - k_wide]), run_time=0.6)
        self.wait(1.5)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"The Sun's tilt needs e = {wide['required_e']:.2f} at {wide['a_au']:.0f} AU, "
                  f"matching the paper's {wide['published_required_e']:.2f}.", settle=1.0)
