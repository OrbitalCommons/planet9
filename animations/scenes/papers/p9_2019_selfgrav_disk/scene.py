"""Sefilian & Touma (2018) -- shepherding in a self-gravitating disk.

A massive, eccentric disk of trans-Neptunian objects forces the apsides of the
orbits embedded in it. The scene draws the crate's disk (its own rings), then
the two computed results: how fast the disk turns an orbit compared with the
giant planets, and the secular phase plane that decides which orbits the disk
holds. The crate's linear model confines orbits aligned with the disk and only
at low eccentricity; the paper finds anti-aligned confinement of eccentric
orbits. Both are shown. Data: anim.json -> papers -> p9-2019-selfgrav-disk.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Annulus,
    Circle,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    LaggedStart,
    Line,
    Scene,
    VGroup,
    VMobject,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, timing
from p9_manim.plot import Plot

CRATE = "p9-2019-selfgrav-disk"


def period_label(yr):
    """Tick text for a period in years: Myr below a Gyr, Gyr above."""
    return f"{yr / 1e6:g} Myr" if yr < 1e9 else f"{yr / 1e9:g} Gyr"


def polyline(points, color, stroke_width=2.2, opacity=1.0):
    m = VMobject(color=color, stroke_width=stroke_width)
    m.set_points_as_corners(points)
    return m.set_stroke(opacity=opacity)


def swatch_row(color, text, font_size=17):
    return VGroup(Line(LEFT * 0.2, RIGHT * 0.2, color=color, stroke_width=4),
                  layout.label(text, font_size=font_size, color=color)).arrange(RIGHT, buff=0.16)


class SelfgravDisk2019(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        disk = d["disk"]
        a_test = d["a_test_au"]
        disk_mass = f"{disk['mass_earth']:.0f} Earth-mass"

        self.add(paper.scene_header(CRATE))

        # 1. the disk itself: the crate's confocal, apsidally aligned rings
        centre = np.array([-2.8, 0.2, 0.0])
        scale = 2.6 / disk["a_out_au"]
        sig = np.array([r["sigma_earth_per_au2"] for r in disk["rings"]])
        rings = VGroup()
        for r, s in zip(disk["rings"], sig):
            weight = np.log10(s / sig.min()) / np.log10(sig.max() / sig.min())
            rings.add(orbits.ellipse_orbit(
                r["a_au"] * scale, r["e"], color=P.ORANGE, varpi=np.radians(r["varpi_deg"]),
                stroke_width=1.2 + 2.2 * weight, opacity=0.35 + 0.55 * weight).shift(centre))
        sun = orbits.sun(radius=0.07).move_to(centre)
        apse = Line(centre, centre + RIGHT * disk["a_out_au"] * (1 - disk["e"]) * scale,
                    color=P.FG, stroke_width=2.0)
        facts = VGroup(
            layout.label("the disk", font_size=22, color=P.ORANGE, weight="BOLD"),
            layout.label(f"{disk['mass_earth']:.0f} Earth masses of small bodies", font_size=18),
            layout.label(f"from {disk['a_in_au']:.0f} to {disk['a_out_au']:.0f} AU", font_size=18),
            layout.label(f"every ring is an ellipse, e = {disk['e']:.1f}", font_size=18),
            layout.label("all rings point the same way", font_size=18),
            layout.label("thicker line = more mass", font_size=18),
        ).arrange(DOWN, buff=0.22, aligned_edge=LEFT).move_to([3.9, 0.4, 0])
        self.play(FadeIn(sun), LaggedStart(*[Create(r) for r in rings], lag_ratio=0.08),
                  run_time=2.0)
        cap = layout.say(self, "No planet. A heavy, lopsided disk of small bodies beyond "
                         "Neptune.", hold=False)
        self.play(Create(apse), LaggedStart(*[FadeIn(f) for f in facts], lag_ratio=0.3),
                  run_time=2.4)
        self.wait(2.6)

        # 2. computed: who turns the orbit faster, the disk or the planets?
        radii = np.array(d["radii_au"])
        ax = Plot((60, 700), (1e6, 1e11), [60, 100, 200, 400, 700],
                  [1e6, 1e7, 1e8, 1e9, 1e10, 1e11], "size of the orbit  (AU)",
                  "one full turn of its long axis", width=8.4, height=4.3,
                  centre=(-0.1, 0.55), x_log=True, y_log=True, y_fmt=period_label)
        heavy = ax.curve(radii, d["disk_period_yr"], P.ORANGE)
        light = ax.curve(radii, d["light_disk_period_yr"], P.ORANGE, stroke_width=2.0)
        light.set_stroke(opacity=0.6)
        planets = ax.curve(radii, d["planets_period_vs_a_yr"], P.PURPLE)
        age = ax.hline(d["age_yr"], P.RED, stroke_width=2)
        lo, hi = d["paper_period_range_yr"]
        band = ax.band(60, 700, lo, hi, P.TEAL, opacity=0.10)
        tag_planets = layout.label("giant planets", font_size=16, color=P.PURPLE)
        tag_planets.next_to(ax.p(700, d["planets_period_vs_a_yr"][-1]), RIGHT, buff=0.12)
        tag_light = layout.label(f"{d['light_disk_earth']:.0f} M⊕ disk", font_size=16,
                                 color=P.ORANGE)
        tag_light.next_to(ax.p(700, d["light_disk_period_yr"][-1]), RIGHT, buff=0.12)
        if tag_planets.get_bottom()[1] - tag_light.get_top()[1] < 0.08:
            tag_planets.shift(UP * 0.1)
            tag_light.shift(DOWN * 0.1)
        tag_heavy = layout.label(f"{disk['mass_earth']:.0f} M⊕ disk", font_size=16,
                                 color=P.ORANGE)
        tag_heavy.next_to(ax.p(700, d["disk_period_yr"][-1]), RIGHT, buff=0.12)
        age_lab = layout.label("age of the Solar System", font_size=16, color=P.RED)
        age_lab.next_to(ax.p(60, d["age_yr"]), UP + RIGHT, buff=0.1)
        band_lab = layout.label(f"paper's scaling: {lo / 1e6:.0f} to {hi / 1e6:.0f} Myr",
                                font_size=16, color=P.TEAL)
        band_lab.next_to(ax.p(60, lo), UP + RIGHT, buff=0.1)

        self.play(FadeOut(VGroup(rings, sun, apse, facts)), FadeOut(cap), FadeIn(ax),
                  run_time=0.9)
        cap = layout.say(self, "The giant planets slowly turn the long axis of every orbit.",
                         hold=False)
        self.play(Create(planets), FadeIn(tag_planets), run_time=1.4)
        self.play(Create(age), FadeIn(age_lab), run_time=0.7)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.2)

        cross_y = float(np.interp(np.log10(d["crossover_au"]), np.log10(radii),
                                  np.log10(d["disk_period_yr"])))
        cross = Dot(ax.p(d["crossover_au"], 10 ** cross_y), radius=0.09, color=P.FG)
        cross_lab = layout.label(f"{d['crossover_au']:.0f} AU", font_size=16, color=P.FG)
        cross_lab.next_to(cross, DOWN + RIGHT, buff=0.08)
        cap = layout.say(
            self, f"Beyond {d['crossover_au']:.0f} AU a {disk_mass} disk turns them faster.",
            cap, hold=False)
        self.play(Create(heavy), Create(light), FadeIn(tag_heavy), FadeIn(tag_light),
                  run_time=1.6)
        self.play(FadeIn(cross, scale=2.0), FadeIn(cross_lab), run_time=0.6)
        timing.hold_to_read(self, cap, settle=0.0, extra=-0.8)

        mark = Dot(ax.p(a_test, d["period_yr"]), radius=0.09, color=P.GREEN)
        mark_lab = layout.label(f"{d['period_myr']:.0f} Myr at {a_test:.0f} AU", font_size=16,
                                color=P.GREEN).next_to(mark, DOWN + RIGHT, buff=0.08)
        cap = layout.say(
            self, f"At {a_test:.0f} AU one turn takes {d['period_myr']:.0f} million years.",
            cap, hold=False)
        self.play(FadeIn(mark, scale=2.0), FadeIn(mark_lab), run_time=0.6)
        self.play(FadeIn(band), FadeIn(band_lab), run_time=0.7)
        timing.hold_to_read(self, cap, settle=0.3, extra=-0.5)

        # 3. computed: the secular phase plane at the test orbit
        origin = np.array([-2.6, 0.5, 0.0])
        unit = 2.4
        rim = Circle(radius=unit, color=P.SUBTLE, stroke_width=1.5).move_to(origin)
        e_lo = d["etno_e_min"]
        etno_zone = Annulus(inner_radius=e_lo * unit, outer_radius=unit, color=P.GREEN,
                            stroke_width=0).set_fill(P.GREEN, opacity=0.16).move_to(origin)
        axes_lines = VGroup(
            Line(origin + LEFT * unit, origin + RIGHT * unit, color=P.MUTED, stroke_width=1),
            Line(origin + DOWN * unit, origin + UP * unit, color=P.MUTED, stroke_width=1),
        ).set_stroke(opacity=0.5)
        diag = np.array([np.cos(np.pi / 4), np.sin(np.pi / 4), 0.0])
        ends = VGroup(
            layout.label("pointing with\nthe disk", font_size=16, line_spacing=0.9)
            .next_to(origin + RIGHT * unit, RIGHT, buff=0.15),
            layout.label("pointing\nopposite", font_size=16, line_spacing=0.9)
            .next_to(origin + LEFT * unit, LEFT, buff=0.15),
            layout.label("e = 1", font_size=16)
            .next_to(origin + diag * unit, UP + RIGHT, buff=0.06),
        )
        trajs = VGroup()
        for t in d["trajectories"]:
            pts = [origin + unit * np.array([k, h, 0.0]) for k, h in zip(t["k"], t["h"])]
            inside = [p for p, k, h in zip(pts, t["k"], t["h"]) if k * k + h * h <= 1.0]
            col = P.ORANGE if t["librates"] else P.TEAL
            trajs.add(polyline(pts if len(inside) == len(pts) else inside, col,
                               stroke_width=2.6 if t["librates"] else 2.0,
                               opacity=0.95 if t["librates"] else 0.75))
        ang = np.radians(d["forced_dvarpi_deg"])
        forced = Dot(origin + unit * d["e_forced"] * np.array([np.cos(ang), np.sin(ang), 0]),
                     radius=0.07, color=P.FG).set_z_index(4)
        key = VGroup(
            layout.label(f"one orbit at {a_test:.0f} AU", font_size=20, weight="BOLD"),
            layout.label("distance from the centre:", font_size=17),
            layout.label("how stretched the orbit is (e)", font_size=17),
            swatch_row(P.ORANGE, f"held by the disk: e below {d['e_libration_max']:.2f}"),
            swatch_row(P.TEAL, "not held: free to circle"),
            swatch_row(P.GREEN, f"observed orbits: e above {e_lo:.2f}"),
        ).arrange(DOWN, buff=0.22, aligned_edge=LEFT).move_to([4.45, 0.7, 0])

        self.play(FadeOut(VGroup(ax, heavy, light, planets, age, band, tag_planets, tag_light,
                                 tag_heavy, age_lab, band_lab, cross, cross_lab, mark,
                                 mark_lab)), FadeOut(cap),
                  FadeIn(rim), FadeIn(axes_lines), FadeIn(ends), FadeIn(key[:3]), run_time=0.9)
        cap = layout.say(self, "Each curve tracks one orbit as the disk tugs on it.", hold=False)
        self.play(LaggedStart(*[Create(t) for t in trajs], lag_ratio=0.12), FadeIn(forced),
                  run_time=2.2)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.2)
        riders = VGroup(*[Dot(t.get_start(), radius=0.07, color=t.get_color()).set_z_index(5)
                          for t in trajs])
        cap = layout.say(self, "Small loops stay pointed along the disk. Larger ones circle "
                         "freely.", cap, hold=False)
        self.play(FadeIn(riders), FadeIn(key[3:5]), run_time=0.5)

        # in the linear model every loop takes the same time; the riders keep
        # going round for the rest of the scene
        def ride(path):
            def step(m, dt):
                m.lap = (m.lap + dt / 5.0) % 1.0
                m.move_to(path.point_from_proportion(m.lap))
            return step

        for r, t in zip(riders, trajs):
            r.lap = 0.0
            r.add_updater(ride(t))
        self.wait(4.0)
        cap = layout.say(self, "The observed orbits are far more stretched than any it holds.",
                         cap, hold=False)
        self.play(FadeIn(etno_zone), FadeIn(key[5]), run_time=0.9)
        timing.hold_to_read(self, cap, settle=0.5)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"This simple model holds {d['n_etno_librating']} of "
                  f"{len(d['etno_eccentricities'])} observed orbits. "
                  "The paper's fuller model holds them, opposite the disk.", settle=1.5)
