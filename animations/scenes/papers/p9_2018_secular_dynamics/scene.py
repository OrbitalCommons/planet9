"""Li, Hadden, Payne & Holman (2018) -- the secular dynamics of TNOs and Planet Nine.

Averaged over their orbits, Planet Nine and a distant TNO exchange only slow
torques, so the TNO's state is a point in the eccentricity-vector plane
(k, h) = e (cos Δϖ, sin Δϖ) that drifts along a level curve of the conserved
secular Hamiltonian. Two TNOs with the same 60 AU perihelion are followed:
at 150 AU the giant planets' precession wins and the apse circulates; at 300 AU
Planet Nine's torque wins and the apse librates about anti-alignment. The
switch-over sits where the giants' free precession period grows longer than the
age of the Solar System. Reproduced in p9-2018-secular-dynamics; the Hamiltonian
maps, traced trajectories, precession periods and a_crit shown here are the
crate's own (anim.json -> papers -> p9-2018-secular-dynamics).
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
    DashedVMobject,
    Dot,
    FadeIn,
    FadeOut,
    Scene,
    ValueTracker,
    VGroup,
    VMobject,
    always_redraw,
    linear,
    rate_functions,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, widgets

CRATE = "p9-2018-secular-dynamics"

PLANE_CENTRE = np.array([-3.2, 0.5, 0.0])
PLANE_SIDE = 4.3
PLANE_LIM = 0.92           # half-width of the plotted plane, in eccentricity
RIM_E = 0.9                # the dashed rim: the largest eccentricity mapped
SUN_POS = np.array([3.8, 0.5, 0.0])
AU_SCALE = 0.004           # scene units per AU in the top view


def contour_path(axis, grid, level):
    """Marching squares on the exported Hamiltonian grid: every segment where
    H crosses ``level``, as (k, h) point pairs. grid[i][j] is at
    (k, h) = (axis[j], axis[i]); cells touching a null corner are skipped."""
    segs = []
    n = len(axis)
    for i in range(n - 1):
        for j in range(n - 1):
            c = (grid[i][j], grid[i][j + 1], grid[i + 1][j + 1], grid[i + 1][j])
            if any(v is None for v in c):
                continue
            xy = ((axis[j], axis[i]), (axis[j + 1], axis[i]),
                  (axis[j + 1], axis[i + 1]), (axis[j], axis[i + 1]))
            pts = []
            for m in range(4):
                v0, v1 = c[m] - level, c[(m + 1) % 4] - level
                if (v0 < 0) != (v1 < 0):
                    t = v0 / (v0 - v1)
                    p0, p1 = xy[m], xy[(m + 1) % 4]
                    pts.append((p0[0] + t * (p1[0] - p0[0]), p0[1] + t * (p1[1] - p0[1])))
            for m in range(0, len(pts) - 1, 2):
                segs.append((pts[m], pts[m + 1]))
    return segs


def contour_map(ax, portrait, n_levels=22):
    """Level curves of H at evenly spaced quantiles, as one faint VMobject."""
    axis = portrait["axis"]
    grid = portrait["h_grid"]
    vals = np.array([v for row in grid for v in row if v is not None])
    levels = np.quantile(vals, np.linspace(0.02, 0.98, n_levels))
    vm = VMobject(stroke_color=P.FG, stroke_width=1.3, stroke_opacity=0.4)
    for lev in levels:
        for p0, p1 in contour_path(axis, grid, lev):
            vm.start_new_path(ax.c2p(*p0))
            vm.add_line_to(ax.c2p(*p1))
    return vm


def plane():
    """The (k, h) eccentricity-vector plane, P9's perihelion along +k."""
    lim = PLANE_LIM
    ax = widgets.axes([-lim, lim, 0.5], [-lim, lim, 0.5], x_length=PLANE_SIDE,
                      y_length=PLANE_SIDE, shift_down=0)
    ax.move_to(PLANE_CENTRE)
    ax.set_stroke(opacity=0.5)
    rim = DashedVMobject(Circle(radius=ax.x_axis.unit_size * RIM_E, color=P.MUTED,
                                stroke_width=1.5), num_dashes=60).move_to(ax.c2p(0, 0))
    key = VGroup(
        layout.label("arrow length: how stretched the orbit is", font_size=16, color=P.FG),
        layout.label("arrow direction: which way the orbit points", font_size=16, color=P.FG),
    ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
    key.next_to(ax, DOWN, buff=0.12)
    aligned = layout.label("lined up with\nPlanet Nine", font_size=16, color=P.BLUE)
    aligned.next_to(ax, RIGHT, buff=0.1)
    anti = layout.label("opposite\nPlanet Nine", font_size=16, color=P.BLUE)
    anti.next_to(ax, LEFT, buff=0.1)
    return ax, VGroup(ax, rim, key, aligned, anti)


def top_view(p9):
    """Sun, Neptune and Planet Nine's orbit seen from above, perihelion to +x."""
    s = AU_SCALE
    p9_orbit = orbits.ellipse_orbit(p9["a_au"] * s, p9["e"], color=P.BLUE, varpi=0.0,
                                    stroke_width=2.5).shift(SUN_POS)
    peri = SUN_POS + np.array([p9["a_au"] * (1 - p9["e"]) * s, 0, 0])
    p9_lab = layout.label("Planet Nine's orbit", font_size=17, color=P.BLUE, weight="BOLD")
    p9_lab.next_to(p9_orbit, UP, buff=0.12)
    nep = Circle(radius=dataio.body("Neptune")["a_au"] * s, color=P.MUTED,
                 stroke_width=1).move_to(SUN_POS)
    sun = orbits.sun(radius=0.08).move_to(SUN_POS)
    title = layout.label("seen from above", font_size=16, color=P.FG)
    title.next_to(p9_lab, UP, buff=0.1)
    return VGroup(title, p9_orbit, p9_lab, nep, sun, Dot(peri, radius=0.05, color=P.BLUE))


def tracer(ax, portrait):
    """One traced secular trajectory driven by a clock in Myr: the state point
    in the plane, its eccentricity vector, its trail, and the orbit it stands
    for in the top view. Returns (clock, period, trail, live mobjects)."""
    path = portrait["path"]
    k = np.array(path["k"])
    h = np.array(path["h"])
    t = np.array(path["t_myr"])
    a = portrait["a_au"]
    clock = ValueTracker(0.0)

    def state():
        tt = clock.get_value()
        return float(np.interp(tt, t, k)), float(np.interp(tt, t, h))

    trail = VMobject(stroke_color=P.GREEN, stroke_width=3)
    trail.set_points_as_corners([ax.c2p(k[0], h[0]), ax.c2p(k[0], h[0])])

    def grow_trail(m):
        n = int(np.searchsorted(t, clock.get_value()))
        pts = [ax.c2p(k[i], h[i]) for i in range(max(n, 1))]
        pts.append(ax.c2p(*state()))
        m.set_points_as_corners(pts)

    trail.add_updater(grow_trail)
    vec = always_redraw(lambda: Arrow(ax.c2p(0, 0), ax.c2p(*state()), buff=0,
                                      color=P.GREEN, stroke_width=3,
                                      max_tip_length_to_length_ratio=0.08))
    dot = always_redraw(lambda: Dot(ax.c2p(*state()), radius=0.07, color=P.GREEN))

    def etno():
        kk, hh = state()
        return orbits.ellipse_orbit(a * AU_SCALE, float(np.hypot(kk, hh)), color=P.GREEN,
                                    varpi=float(np.arctan2(hh, kk)),
                                    stroke_width=2.5).shift(SUN_POS)

    orbit = always_redraw(etno)
    stamp = always_redraw(lambda: layout.label(
        f"{clock.get_value():3.0f} million years", font_size=17, color=P.FG,
        weight="BOLD").move_to(ax.c2p(0, PLANE_LIM) + UP * 0.22))
    return clock, float(t[-1]), trail, VGroup(vec, dot, orbit, stamp)


def run(scene, clock, period, trail, run_time):
    scene.add(trail)
    scene.play(clock.animate.set_value(period), run_time=run_time, rate_func=linear)
    trail.clear_updaters()


def orbit_label(portrait):
    lab = layout.label(f"test orbit at {portrait['a_au']:.0f} AU, closest approach "
                       f"{portrait['q_au']:.0f} AU", font_size=16, color=P.GREEN)
    return lab.move_to(SUN_POS + np.array([-0.5, -2.45, 0]))


class SecularDynamics2018(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        p9 = d["p9"]
        inner, outer = d["portraits"]
        age_myr = d["solar_system_age_gyr"] * 1000
        self.add(paper.scene_header(CRATE))

        # 1. the plane: one point is one orbit
        ax, frame = plane()
        view = top_view(p9)
        self.play(FadeIn(frame), FadeIn(view), run_time=1.0)
        lab_a = orbit_label(inner)
        clock, T_in, trail, live = tracer(ax, inner)
        self.play(FadeIn(live), FadeIn(lab_a), run_time=0.6)
        cap = layout.say(self, "Each point on the left map is one orbit, drawn on the right.",
                         settle=0.4)

        # 2. at 150 AU the apse circulates
        cmap = contour_map(ax, inner)
        cap = layout.say(self, "Averaged over many laps, the orbit must drift along a grey curve.",
                         cap, hold=False)
        self.play(Create(cmap), run_time=2.2)
        self.wait(0.8)
        cap = layout.say(
            self, f"At {inner['a_au']:.0f} AU the giant planets win. "
            "The orbit swings all the way round.", cap, hold=False)
        run(self, clock, T_in, trail, run_time=6.0)
        self.wait(0.6)

        # 3. at 300 AU the apse librates about anti-alignment
        cmap2 = contour_map(ax, outer)
        lab_b = orbit_label(outer)
        clock2, T_out, trail2, live2 = tracer(ax, outer)
        self.play(FadeOut(VGroup(live, trail, cmap, lab_a)), run_time=0.5)
        self.play(Create(cmap2), FadeIn(lab_b), FadeIn(live2), run_time=1.2)
        cap = layout.say(
            self, f"At {outer['a_au']:.0f} AU Planet Nine wins. "
            "The orbit only rocks, opposite the planet.", cap, hold=False)
        run(self, clock2, T_out, trail2, run_time=6.0)
        lo, hi = outer["dvarpi_min_deg"], outer["dvarpi_max_deg"]
        rays = VGroup(*[DashedLine(ax.c2p(0, 0), ax.c2p(RIM_E * np.cos(np.radians(g)),
                                                        RIM_E * np.sin(np.radians(g))),
                                   color=P.ORANGE, stroke_width=2) for g in (lo, hi)])
        swing = layout.label(f"it rocks ±{0.5 * (hi - lo):.0f}° either side of opposite",
                             font_size=17, color=P.ORANGE)
        swing.next_to(lab_b, UP, buff=0.14)
        self.play(Create(rays), FadeIn(swing), run_time=0.8)
        self.wait(1.6)
        self.play(FadeOut(VGroup(frame, view, cmap2, live2, trail2, rays, lab_b, swing)),
                  FadeOut(cap), run_time=0.5)

        # 4. why the switch: the giants' precession clock runs out
        pre = d["precession"]
        a_arr = np.array(pre["a_au"])
        lg = np.log10(np.array(pre["period_myr"]) / 1000.0) + 2.0  # 0 = 10 Myr
        lg_age = np.log10(age_myr / 1000.0) + 2.0
        ax2, labels = widgets.labeled_axes(
            [75, 475, 50], [0, 4, 1], x_label="average distance of the orbit from the Sun (AU)",
            numbers=False, x_length=9.0, y_length=4.0, shift_down=-0.4, font_size=22)
        ax2.x_axis.add_numbers(range(100, 475, 50), font_size=22)
        labels[0].next_to(ax2, DOWN, buff=0.12)
        VGroup(ax2, labels).shift(RIGHT * 0.9)
        yticks = VGroup(*[layout.label(t, font_size=16, color=P.FG)
                          .next_to(ax2.c2p(75, v), LEFT, buff=0.12)
                          for v, t in zip(range(0, 5), ["10 million yr", "100 million yr",
                                                           "1 billion yr", "10 billion yr",
                                                           "100 billion yr"])])
        labels.add(layout.label("time for one full turn of the orbit", font_size=16, color=P.FG)
                   .rotate(np.pi / 2).next_to(yticks, LEFT, buff=0.12))
        curve = widgets.curve(ax2, a_arr, lg, color=P.ORANGE)
        age = DashedLine(ax2.c2p(75, lg_age), ax2.c2p(475, lg_age), color=P.FG, stroke_width=2)
        age_lab = layout.label("age of the Solar System", font_size=16, color=P.FG)
        age_lab.next_to(age, DOWN, buff=0.08).align_to(age, RIGHT)
        self.play(Create(ax2), FadeIn(labels), FadeIn(yticks), run_time=0.6)
        cap = layout.say(self, "Farther out, the giant planets turn an orbit ever more slowly.",
                         hold=False)
        self.play(Create(curve), run_time=2.0)
        self.play(Create(age), FadeIn(age_lab), run_time=0.8)

        # a probe rides the curve up to where one turn takes the Solar System's age
        a_cross = float(np.interp(lg_age, lg, a_arr))
        probe_a = ValueTracker(float(a_arr[0]))
        probe = always_redraw(lambda: Dot(
            ax2.c2p(probe_a.get_value(), float(np.interp(probe_a.get_value(), a_arr, lg))),
            radius=0.09, color=P.ORANGE).set_z_index(5))
        self.play(FadeIn(probe), run_time=0.3)
        self.play(probe_a.animate.set_value(a_cross), run_time=2.0,
                  rate_func=rate_functions.smooth)
        probe.clear_updaters()

        a_crit = d["a_crit_au"]
        a_pub = d["published_a_threshold_au"]
        m_crit = widgets.marker_line(ax2, a_crit, (0, 4), f"switch here: {a_crit:.0f} AU",
                                     color=P.GREEN, font_size=16, side=LEFT)
        m_pub = widgets.marker_line(ax2, a_pub, (0, 3.5), f"paper: about {a_pub:.0f} AU",
                                    color=P.FG, font_size=16, side=RIGHT)
        zone = layout.label("Planet Nine\nin control", font_size=18, color=P.BLUE)
        zone.move_to(ax2.c2p(410, 1.0))
        spin = layout.label("giant planets\nin control", font_size=18, color=P.FG)
        spin.move_to(ax2.c2p(125, 3.1))
        cap = layout.say(self, "Planet Nine takes over near where one turn outlasts the "
                         "Solar System.", cap, hold=False)
        self.play(Create(m_crit), Create(m_pub), run_time=1.0)
        self.play(FadeIn(zone), FadeIn(spin), run_time=0.8)
        self.wait(2.2)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Past about {a_crit:.0f} AU, Planet Nine's steady pull alone "
            "holds orbits opposite it.", settle=1.0)
