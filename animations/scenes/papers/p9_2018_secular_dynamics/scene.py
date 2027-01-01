"""Li, Hadden, Payne & Holman (2018) -- the secular dynamics of TNOs and Planet Nine.

Averaged over their orbits, Planet Nine and a distant TNO exchange only slow
torques, so the TNO's state is a point in the eccentricity-vector plane
(k, h) = e (cos Δϖ, sin Δϖ) that drifts along a level curve of the conserved
secular Hamiltonian. Two TNOs with the same 60 AU perihelion are followed:
at 150 AU the giant planets' precession wins and the apse circulates; at 300 AU
Planet Nine's torque wins and the apse librates about anti-alignment. The
switch-over is the paper's Fig. 17: for three Planet Nine eccentricities, the
pericentre of the anti-aligned libration centre against semi-major axis, each
line starting at the critical semi-major axis, with the paper's circles on top.
Reproduced in p9-2018-secular-dynamics; the Hamiltonian maps, traced
trajectories, Fig. 17 curves and a_crit shown here are the crate's own
(anim.json -> papers -> p9-2018-secular-dynamics).
"""
import numpy as np
from manim import (
    DL,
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
    aligned = layout.label("lined up with\nPlanet9", font_size=16, color=P.BLUE)
    aligned.next_to(ax, RIGHT, buff=0.1)
    anti = layout.label("opposite\nPlanet9", font_size=16, color=P.BLUE)
    anti.next_to(ax, LEFT, buff=0.1)
    return ax, VGroup(ax, rim, key, aligned, anti)


def top_view(p9):
    """Sun, Neptune and Planet Nine's orbit seen from above, perihelion to +x."""
    s = AU_SCALE
    p9_orbit = orbits.ellipse_orbit(p9["a_au"] * s, p9["e"], color=P.BLUE, varpi=0.0,
                                    stroke_width=2.5).shift(SUN_POS)
    peri = SUN_POS + np.array([p9["a_au"] * (1 - p9["e"]) * s, 0, 0])
    p9_lab = layout.label("Planet9's orbit", font_size=17, color=P.BLUE, weight="BOLD")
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
            self, f"At {outer['a_au']:.0f} AU Planet9 wins. "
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

        # 4. where the switch happens, for three Planet9 orbits (the paper's Fig. 17)
        ax2, labels = widgets.labeled_axes(
            [150, 1000, 50], [40, 120, 20],
            x_label="average distance of the orbit from the Sun (AU)",
            numbers=False, x_length=8.6, y_length=4.0, shift_down=-0.3, font_size=22)
        ax2.x_axis.add_numbers(range(200, 1001, 200), font_size=22)
        ax2.y_axis.add_numbers(range(40, 121, 20), font_size=22)
        labels[0].next_to(ax2, DOWN, buff=0.12)
        labels.add(layout.label("closest approach of the pinned orbit (AU)", font_size=16,
                                color=P.FG).rotate(np.pi / 2).next_to(ax2, LEFT, buff=0.55))
        VGroup(ax2, labels).shift(RIGHT * 0.3)
        self.play(Create(ax2), FadeIn(labels), run_time=0.6)
        cap = layout.say(self, "Each line: where an orbit sits pinned opposite Planet9.",
                         hold=False)

        colors = [P.BLUE, P.ORANGE, P.PURPLE]
        lines, ours, theirs, names = VGroup(), VGroup(), VGroup(), VGroup()
        for f, col in zip(d["fig17"], colors):
            c = f["curve"]
            lines.add(widgets.curve(ax2, np.array(c["a_au"]), np.array(c["rp_au"]), color=col))
            ours.add(Dot(ax2.c2p(f["a_crit_au"], f["rp_crit_au"]), radius=0.08, color=col)
                     .set_z_index(5))
            pp = f["paper"]
            theirs.add(Circle(radius=0.13, color=P.FG, stroke_width=2.5)
                       .move_to(ax2.c2p(pp["a_au"], pp["rp_au"])).set_z_index(6))
            names.add(layout.label(f"Planet9 eccentricity {f['e9']:.1f}", font_size=16, color=col)
                      .next_to(ax2.c2p(c["a_au"][-1], c["rp_au"][-1]), UP, buff=0.1)
                      .align_to(ax2.c2p(1000, 0), RIGHT))
        names.arrange(DOWN, buff=0.08, aligned_edge=RIGHT).next_to(ax2.c2p(1000, 120), DL,
                                                                   buff=0.15)
        self.play(*[Create(m) for m in lines], FadeIn(names), run_time=2.0)
        cap = layout.say(self, "Each line starts where Planet9 takes over. "
                         "A rounder Planet9 starts farther out.", cap, hold=False)
        self.play(FadeIn(ours), run_time=0.6)
        self.wait(0.6)
        key = VGroup(
            VGroup(Dot(radius=0.07, color=P.FG), layout.label("our switch-on points",
                   font_size=16, color=P.FG)).arrange(RIGHT, buff=0.15),
            VGroup(Circle(radius=0.11, color=P.FG, stroke_width=2.5),
                   layout.label("the paper's", font_size=16, color=P.FG)).arrange(RIGHT, buff=0.15),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        key.next_to(names, DOWN, buff=0.25).align_to(names, RIGHT)
        cap = layout.say(self, "The paper's circles sit on our points.", cap, hold=False)
        self.play(Create(theirs), FadeIn(key), run_time=1.0)
        self.wait(2.2)
        self.play(FadeOut(cap), run_time=0.3)

        a_crit = d["a_crit_au"]
        layout.show_takeaway(
            self, f"Past about {a_crit:.0f} AU, Planet9's steady pull alone "
            "holds orbits opposite it.", settle=1.0)
