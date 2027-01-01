"""Preface A -- Foundations: the hook, Newton's ellipse, and Kepler's laws.

Scenes: P00Hook, P01Ellipse, P02KeplerLaws.

Every orbit, speed and period on screen comes from
``anim.json -> preface -> a_foundations`` (crates/p9-anim-data/src/preface/a_foundations.rs).
"""
import numpy as np
from manim import (
    Arrow,
    Axes,
    Circle,
    Create,
    DashedLine,
    DashedVMobject,
    Dot,
    DOWN,
    FadeIn,
    FadeOut,
    GrowArrow,
    LEFT,
    Line,
    MoveAlongPath,
    PI,
    Polygon,
    RIGHT,
    Rotate,
    Scene,
    Sector,
    Transform,
    UP,
    ValueTracker,
    VGroup,
    VMobject,
    Write,
    always_redraw,
    rate_functions,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, timing
from p9_manim.stage import panel, poly


def _data():
    return dataio.section("preface")["a_foundations"]


def _pts(xy, scale, origin):
    """Scene points from AU coordinates (x, y[, z]) about ``origin``."""
    o = np.asarray(origin, dtype=float)
    return [o + np.array([scale * p[0], scale * p[1], 0.0]) for p in xy]


def _pointers(varpis_deg, origin, color, length=1.6, width=3.5):
    """Slim arrows from the Sun toward each longitude of perihelion."""
    return VGroup(*[
        Arrow(origin, origin + length * np.array([np.cos(np.deg2rad(v)), np.sin(np.deg2rad(v)), 0.0]),
              buff=0, color=color, stroke_width=width, tip_length=0.16,
              max_tip_length_to_length_ratio=0.12)
        for v in varpis_deg
    ])


class P00Hook(Scene):
    """Goal: the puzzle in one image -- real distant orbits all point one way,
    and a hidden planet on the opposite side could be why."""

    def construct(self):
        d = _data()["hook"]
        nep_a = d["neptune_a"]
        title = layout.title_card("Planet9", "the case for a world we have never seen")
        self.play(Write(title[0]), run_time=1.2)
        self.play(FadeIn(title[1], shift=UP * 0.2))
        self.wait(0.8)
        header = layout.scene_title("PREFACE 00", "Planet9: the case for a world never seen")
        self.play(FadeOut(title), FadeIn(header), run_time=0.8)

        # true-scale map, seen from above the planets' plane
        etnos = d["etnos"]
        allx = [p[0] for o in etnos for p in o["xyz"]] + [p[0] for p in d["p9"]["xyz"]]
        ally = [p[1] for o in etnos for p in o["xyz"]] + [p[1] for p in d["p9"]["xyz"]]
        s = min(7.8 / (max(allx) - min(allx)), 4.2 / (max(ally) - min(ally)))
        origin = np.array([-1.6 - s * (max(allx) + min(allx)) / 2,
                           -0.2 - s * (max(ally) + min(ally)) / 2, 0.0])

        # start close in on Neptune's orbit, then pull back to the true scale
        big = 2.1 / (nep_a * s)
        close_origin = np.array([-2.2, 0.1, 0.0])
        sun = orbits.sun(radius=0.06).move_to(close_origin)
        nep = Circle(radius=nep_a * s, color=P.FG, stroke_width=1.8).move_to(close_origin)
        nep.scale(big, about_point=close_origin)
        nep_lbl = layout.label(f"Neptune's orbit: {nep_a:.0f} AU", font_size=22)
        nep_lbl.next_to(nep, DOWN, buff=0.2)
        nep_dot = Dot(nep.point_at_angle(0.0), radius=0.09, color=P.FG)
        self.play(Create(nep), FadeIn(sun), FadeIn(nep_lbl), FadeIn(nep_dot))
        cap = layout.say(self, "Neptune's orbit marks the edge of the known planets.", hold=False)
        self.play(Rotate(nep_dot, angle=0.9 * PI, about_point=close_origin),
                  run_time=timing.reading_time(cap) + 0.4, rate_func=rate_functions.linear)

        legend = panel([
            (f"Neptune's orbit ({nep_a:.0f} AU)", P.FG),
            (f"{len(etnos)} distant objects", P.GREEN),
            (f"Planet9? ~{d['p9']['mass_earth']:.0f} Earth masses", P.BLUE),
            (f"a = {d['p9']['a']:.0f} AU, never seen", P.BLUE),
        ], anchor=np.array([2.6, 1.6, 0.0]), font_size=20)

        # zoom out to true scale while the distant orbits draw in
        swarm = VGroup(*[poly(_pts(o["xyz"], s, origin), P.GREEN, width=1.8, opacity=0.85)
                         for o in etnos])
        cap = layout.say(self, f"Zoom out to scale: {len(etnos)} real orbits far beyond it (Brown 2017).",
                         cap, hold=False)
        self.play(FadeOut(nep_lbl), FadeOut(nep_dot), nep.animate.scale(1 / big, about_point=close_origin).move_to(origin),
                  sun.animate.move_to(origin),
                  FadeIn(legend[0], shift=LEFT * 0.1), run_time=2.0)
        self.play(Create(swarm, lag_ratio=0.15), FadeIn(legend[1], shift=LEFT * 0.1), run_time=3.0)
        timing.hold_to_read(self, cap, settle=0.0)

        # each orbit's closest-approach direction
        arrow_length = min(1.6, 2.7 - origin[1])
        arrows = _pointers([o["varpi_deg"] for o in etnos], origin, P.GREEN, length=arrow_length)
        cap = layout.say(self, "Arrows: where each orbit comes closest to the Sun.", cap, hold=False)
        self.play(swarm.animate.set_stroke(opacity=0.3), GrowArrow(arrows[0]),
                  *[GrowArrow(a) for a in arrows[1:]], run_time=1.6)
        timing.hold_to_read(self, cap, settle=0.3)
        cap = layout.say(self, "They bunch up on one side. Random orbits would point every way.",
                         cap, settle=0.5)

        p9 = d["p9"]
        p9_orbit = DashedVMobject(poly(_pts(p9["xyz"], s, origin), P.BLUE, width=3.0),
                                  num_dashes=70)
        p9_arrow = _pointers([p9["varpi_deg"]], origin, P.BLUE, length=arrow_length, width=5)
        cap = layout.say(self, "A hidden planet, pointing the opposite way, could hold them there.",
                         cap, hold=False)
        self.play(Create(p9_orbit), run_time=2.2)
        self.play(GrowArrow(p9_arrow[0]), FadeIn(legend[2:], shift=LEFT * 0.1))
        timing.hold_to_read(self, cap, settle=0.3)

        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(self, "Distant orbits line up. Is an unseen planet herding them?",
                             settle=1.2)


class P01Ellipse(Scene):
    """Goal: an inverse-square pull turns every bound launch into an ellipse
    with the Sun at one focus; speed sets the size, and a, e name the shape."""

    def construct(self):
        d = _data()
        L = d["launch"]
        self.add(layout.scene_title("PREFACE 01", "Why orbits are ellipses"))

        law = layout.equation_card(r"F = \frac{G M_\odot\, m}{r^2}").scale(0.9)
        law.move_to(np.array([-4.7, 2.3, 0.0]))
        s = 0.05
        S = np.array([1.9, 0.15, 0.0])
        sun = orbits.sun(radius=0.12).move_to(S)
        r0 = L["r0_au"]
        launch_pt = S + RIGHT * r0 * s
        pad = Dot(launch_pt, radius=0.05, color=P.FG)
        pad_lbl = layout.label(f"start: {r0:.0f} AU out,\nNeptune's distance", font_size=17, color=P.FG)
        pad_lbl.next_to(pad, DOWN + RIGHT, buff=0.1)

        cap = layout.say(self, "Newton: one pull toward the Sun, weakening as 1/r squared.", hold=False)
        self.play(FadeIn(law[0]), Write(law[1]), FadeIn(sun))
        timing.hold_to_read(self, cap, settle=0.0)
        cap = layout.say(self, "Throw a body sideways from Neptune's distance. Vary only the speed.",
                         cap, hold=False)
        self.play(FadeIn(pad), FadeIn(pad_lbl))

        corner = np.array([-6.6, 1.35, 0.0])
        rows = panel([("launch speed", P.FG), ("", P.FG), ("", P.FG)], anchor=corner)
        self.add(rows[0])
        done = VGroup()
        arrow = None
        x_max, y_lo, y_hi = 6.8, -2.6, 3.0       # keep every trail on the stage
        for path in L["paths"]:
            pts = _pts(path["xy"], s, S)
            for j, p in enumerate(pts):
                if abs(p[0]) > x_max or not (y_lo < p[1] < y_hi):
                    pts = pts[:j]
                    break
            v = path["speed_kms"]
            new_arrow = Arrow(launch_pt, launch_pt + UP * 0.26 * v, buff=0, color=P.ORANGE,
                              stroke_width=5, max_tip_length_to_length_ratio=0.12)
            if path["bound"]:
                shape = "circle" if path["e"] < 0.01 else f"ellipse, e = {path['e']:.2f}"
                reach = f"closest {path['q']:.0f} AU, farthest {path['big_q']:.0f} AU"
            else:
                shape = "escapes: never returns"
                reach = f"escape speed = {L['v_esc_kms']:.2f} km/s"
            new_rows = panel([("launch speed", P.FG), (f"{v:.2f} km/s", P.ORANGE),
                              (shape, P.FG), (reach, P.FG)], anchor=corner)
            anims = [FadeOut(rows), FadeIn(new_rows)]
            anims.append(GrowArrow(new_arrow) if arrow is None else Transform(arrow, new_arrow))
            self.play(*anims, run_time=0.6)
            rows = new_rows
            if arrow is None:
                arrow = new_arrow
            k = ValueTracker(1)
            trail = always_redraw(lambda: poly(pts[: max(2, int(k.get_value()))], P.FG, width=3))
            body = always_redraw(lambda: Dot(pts[min(len(pts) - 1, int(k.get_value()))],
                                             radius=0.07, color=P.FG))
            self.add(trail, body)
            self.play(k.animate.set_value(len(pts) - 1), run_time=1.9 if path["bound"] else 1.2,
                      rate_func=rate_functions.linear)
            trail.clear_updaters()
            self.remove(body)
            self.play(trail.animate.set_stroke(color=P.MUTED, width=1.8), run_time=0.3)
            done.add(trail)
            if path["bound"] and path["e"] < 0.01:
                cap = layout.say(self, f"At {v:.1f} km/s: a circle. That is just how fast Neptune moves.",
                                 cap, settle=0.2)
                cap = layout.say(self, "Faster: it swings farther out. Fast enough, and it never returns.",
                                 cap, hold=False)

        # energy sets the size: one write, one caption, with the paths still on screen
        vv = layout.equation_card(
            r"v^2 = G M_\odot \left(\frac{2}{r}-\frac{1}{a}\right)").scale(0.8)
        vv.move_to(law, aligned_edge=LEFT)
        cap = layout.say(self, "Speed sets the size a. At escape speed, a runs off to infinity.",
                         cap, hold=False)
        self.play(FadeOut(law), FadeIn(vv[0]), Write(vv[1]), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.2)
        cap = layout.say(self, "Every bound path is an ellipse, with the Sun at one focus.", cap,
                         hold=False)
        bound = VGroup(*[t for t, p in zip(done, L["paths"]) if p["bound"]])
        self.play(bound.animate.set_stroke(color=P.GREEN, width=2.4), run_time=1.0)
        timing.hold_to_read(self, cap, settle=0.2)
        self._anatomy(d, cap, VGroup(vv, sun, pad, pad_lbl, rows, arrow, done))

    def _anatomy(self, d, cap, old):
        sed = d["sedna"]
        a_au = sed["a"]
        A = 2.6
        s = A / a_au
        C = np.array([-2.4, 0.1, 0.0])
        e = ValueTracker(0.0)

        def geom():
            ev = e.get_value()
            c = A * ev
            return ev, c, C + RIGHT * c

        def ell():
            ev, _, focus = geom()
            return orbits.ellipse_orbit(A, ev, color=P.FG).shift(focus)

        orbit = always_redraw(ell)
        sun = always_redraw(lambda: orbits.sun(radius=0.11).move_to(geom()[2]))
        empty = always_redraw(lambda: Circle(radius=0.07, color=P.MUTED, stroke_width=2)
                              .move_to(C - RIGHT * A * e.get_value()))
        axis = DashedLine(C + LEFT * A, C + RIGHT * A, color=P.MUTED, stroke_width=1.2)
        q_seg = always_redraw(lambda: Line(geom()[2], C + RIGHT * A, color=P.GREEN, stroke_width=6))
        Q_seg = always_redraw(lambda: Line(C + LEFT * A, geom()[2], color=P.ORANGE, stroke_width=6))
        q_lbl = always_redraw(lambda: layout.label("q", font_size=22, color=P.GREEN)
                              .next_to(C + RIGHT * A, RIGHT, buff=0.15))
        Q_lbl = always_redraw(lambda: layout.label("Q", font_size=22, color=P.ORANGE)
                              .next_to((geom()[2] + C + LEFT * A) / 2, DOWN, buff=0.12))

        def rows():
            ev = e.get_value()
            return panel([
                (f"a = {a_au:.0f} AU  (size, held fixed)", P.TEAL),
                (f"e = {ev:.2f}  (stretch)", P.FG),
                (f"q = a(1 - e) = {a_au * (1 - ev):.0f} AU", P.GREEN),
                (f"Q = a(1 + e) = {a_au * (1 + ev):.0f} AU", P.ORANGE),
            ], anchor=np.array([1.3, 2.4, 0.0]), font_size=22, buff=0.28)

        table = always_redraw(rows)
        cap = layout.say(self, "Keep the size a fixed and turn up the stretch e.", cap, hold=False)
        self.play(FadeOut(old), run_time=0.5)
        self.play(Create(orbit), FadeIn(sun), Create(axis))
        self.add(empty, q_seg, Q_seg, q_lbl, Q_lbl)
        self.play(FadeIn(table))
        self.play(e.animate.set_value(0.5), run_time=3.0, rate_func=rate_functions.smooth)
        cap = layout.say(self, "The Sun sits at a focus: q is the closest approach, Q the farthest.",
                         cap, hold=False)
        self.play(e.animate.set_value(sed["e"]), run_time=timing.reading_time(cap) + 0.5,
                  rate_func=rate_functions.smooth)

        for m in (orbit, sun, empty, q_seg, Q_seg, q_lbl, Q_lbl, table):
            m.clear_updaters()
        name = layout.label(f"This is Sedna's real shape: e = {sed['e']:.2f}", font_size=22,
                            color=P.GREEN, weight="BOLD")
        name.next_to(table, DOWN, buff=0.45, aligned_edge=LEFT)
        nep_r = d["hook"]["neptune_a"] * s
        nep = Circle(radius=nep_r, color=P.FG, stroke_width=1.6).move_to(sun.get_center())
        nep_lbl = layout.label("Neptune's orbit", font_size=18, color=P.FG)
        nep_lbl.move_to(sun.get_center() + np.array([1.1, -1.0, 0.0]))
        nep_ptr = Line(nep_lbl.get_corner(UP + LEFT), nep.point_at_angle(-np.pi / 4), color=P.FG,
                       stroke_width=1.2, buff=0.05)
        self.play(orbit.animate.set_color(P.GREEN), FadeIn(name), Create(nep),
                  FadeIn(nep_lbl), Create(nep_ptr))
        ratio = sed["q"] / d["hook"]["neptune_a"]
        cap = layout.say(self, f"Even at its closest, Sedna stays {ratio:.1f} times farther out than Neptune.",
                         cap, hold=False)
        # Sedna runs one lap (by Kepler's equation) while the caption is read
        focus = sun.get_center()
        M = ValueTracker(np.pi)
        body = always_redraw(lambda: Dot(
            focus + orbits.orbit_point(A, sed["e"], orbits.nu_from_mean_anomaly(sed["e"], M.get_value())),
            radius=0.08, color=P.GREEN).set_z_index(5))
        self.add(body)
        self.play(M.animate.set_value(3 * np.pi), run_time=timing.reading_time(cap) + 1.0,
                  rate_func=rate_functions.linear)
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(self, "Gravity makes ellipses: a sets the size, e the stretch, the Sun a focus.",
                             settle=1.5)


class P02KeplerLaws(Scene):
    """Goal: equal areas in equal times (fast when near, slow when far), and
    P^2 = a^3 (far orbits take millennia) -- with real bodies."""

    def construct(self):
        d = _data()
        self.add(layout.scene_title("PREFACE 02", "Kepler's laws: near is fast, far is slow"))
        self._equal_areas()
        self._sedna_clock(d["sedna"])
        self._third_law(d["kepler3"])

    def _equal_areas(self):
        a, e, n = 2.9, 0.7, 10
        C = np.array([-2.6, 0.0, 0.0])
        S = C + RIGHT * a * e
        orbit = orbits.ellipse_orbit(a, e, color=P.FG).shift(S)
        sun = orbits.sun(radius=0.12).move_to(S)

        def pt(M):
            return S + orbits.orbit_point(a, e, orbits.nu_from_mean_anomaly(e, M))

        def sector(M0, M1, color):
            steps = max(3, int(40 * (M1 - M0) / (2 * np.pi / n)))
            corners = [S] + [pt(m) for m in np.linspace(M0, M1, steps)]
            return Polygon(*corners, stroke_width=0.8, color=color).set_fill(color, opacity=0.35)

        colors = [P.GREEN, P.TEAL]
        M = ValueTracker(0.0)
        intro = panel([
            ("each wedge: 1/10 of the orbit's time", P.FG),
            ("and exactly 1/10 of its area", P.FG),
        ], anchor=np.array([1.4, 2.6, 0.0]), font_size=21)
        cap = layout.say(self, "Kepler's second law: in equal times, the Sun-body line sweeps equal areas.",
                         hold=False)
        self.play(Create(orbit), FadeIn(sun), FadeIn(intro))

        def live():
            m = M.get_value()
            k = min(int(m / (2 * np.pi / n)), n - 1)
            m0 = k * 2 * np.pi / n
            if m - m0 < 1e-3:
                return VGroup()
            return sector(m0, m, colors[k % 2])

        wedge = always_redraw(live)
        body = always_redraw(lambda: Dot(pt(M.get_value()), radius=0.08, color=P.FG).set_z_index(4))
        spoke = always_redraw(lambda: Line(S, pt(M.get_value()), color=P.FG, stroke_width=1.5))
        self.add(wedge, spoke, body)
        done = VGroup()
        for k in range(n):
            self.play(M.animate.set_value((k + 1) * 2 * np.pi / n), run_time=0.8,
                      rate_func=rate_functions.linear)
            w = sector(k * 2 * np.pi / n, (k + 1) * 2 * np.pi / n, colors[k % 2])
            done.add(w)
            self.add(w)
        self.remove(wedge)
        ratio = (1 + e) / (1 - e)
        more = panel([
            ("near the Sun: thin wedges, moving fast", P.FG),
            ("far out: fat wedges, crawling", P.FG),
            (f"speed at perihelion: {ratio:.1f}x aphelion", P.ORANGE),
        ], anchor=intro.get_corner(DOWN + LEFT) + DOWN * 0.45, font_size=21)
        self.play(FadeIn(more))
        # the body keeps orbiting while the reader takes in the panel
        self.play(M.animate.set_value(4 * np.pi), run_time=timing.reading_time(more) + 0.5,
                  rate_func=rate_functions.linear)
        self.play(*[FadeOut(m) for m in (orbit, sun, done, spoke, body, intro, more, cap)])

    def _sedna_clock(self, sed):
        kyr = [t / 1000.0 for t in sed["t_yr"]]
        ax = Axes(x_range=[0, 12, 2], y_range=[0, 1000, 200], x_length=7.4, y_length=4.2,
                  axis_config={"color": P.MUTED, "include_tip": False})
        ax.move_to(np.array([-2.3, 0.35, 0.0]))
        for t in range(2, 13, 2):
            ax.add(layout.label(str(t), font_size=17).next_to(ax.c2p(t, 0), DOWN, buff=0.12))
        for r in range(200, 1001, 200):
            ax.add(layout.label(f"{r:,}", font_size=17).next_to(ax.c2p(0, r), LEFT, buff=0.12))
        xl = layout.label("time since perihelion (thousand years)", font_size=18, color=P.FG)
        xl.next_to(ax, DOWN, buff=0.15)
        yl = layout.label("distance from Sun (AU)", font_size=18, color=P.FG).rotate(np.pi / 2)
        yl.next_to(ax, LEFT, buff=0.15)
        band = Polygon(ax.c2p(0, 0), ax.c2p(12, 0), ax.c2p(12, 100), ax.c2p(0, 100),
                       stroke_width=0).set_fill(P.GREEN, opacity=0.22)
        band_lbl = layout.label("closer than 100 AU", font_size=17, color=P.GREEN)
        band_lbl.next_to(ax.c2p(6, 100), UP, buff=0.08)
        curve = VMobject(stroke_color=P.GREEN, stroke_width=3.5)
        curve.set_points_as_corners([ax.c2p(t, r) for t, r in zip(kyr, sed["r_au"])])
        cap = layout.say(self, "The same law, for a real body: Sedna's distance through one orbit.",
                         hold=False)
        self.play(Create(ax), FadeIn(xl), FadeIn(yl), FadeIn(band), FadeIn(band_lbl))
        self.play(Create(curve), run_time=3.5, rate_func=rate_functions.linear)
        pct_out = 100 * (1 - sed["frac_inside_100"])
        facts = panel([
            ("Sedna", P.GREEN),
            (f"one orbit: {sed['period_yr']:,.0f} yr", P.FG),
            (f"inside 100 AU: {sed['yr_inside_100']:.0f} yr", P.FG),
            (f"beyond 100 AU: {pct_out:.0f}% of the time", P.FG),
        ], anchor=np.array([2.6, 2.3, 0.0]), font_size=21)
        cap = layout.say(self, "It races past perihelion, then crawls far out, too faint to see.",
                         cap, hold=False)
        # Sedna itself rides the curve while the panel is read
        sedna = Dot(curve.get_start(), radius=0.09, color=P.GREEN).set_z_index(3)
        self.play(FadeIn(facts), FadeIn(sedna))
        self.play(MoveAlongPath(sedna, curve), run_time=timing.reading_time(facts) + 0.5,
                  rate_func=rate_functions.linear)
        self.play(*[FadeOut(m) for m in (ax, xl, yl, band, band_lbl, curve, facts, sedna, cap)])

    def _third_law(self, k3):
        ax = Axes(x_range=[0, 3, 1], y_range=[0, 4.5, 1], x_length=6.6, y_length=4.4,
                  axis_config={"color": P.MUTED, "include_tip": False})
        ax.move_to(np.array([-2.4, 0.45, 0.0]))
        ticks = VGroup()
        for kx, txt in enumerate(["1", "10", "100", "1000"]):
            ticks.add(layout.label(txt, font_size=17, color=P.FG).next_to(ax.c2p(kx, 0), DOWN, buff=0.12))
        for ky, txt in enumerate(["1", "10", "100", "1,000", "10,000"]):
            ticks.add(layout.label(txt, font_size=17, color=P.FG).next_to(ax.c2p(0, ky), LEFT, buff=0.12))
        xl = layout.label("semi-major axis a (AU)", font_size=18).next_to(ax, DOWN, buff=0.45)
        yl = layout.label("period (years)", font_size=18).rotate(np.pi / 2).next_to(ax, LEFT, buff=0.75)
        line = Line(ax.c2p(0, 0), ax.c2p(3, 4.5), color=P.MUTED, stroke_width=2)

        # the third law: one write, one caption, on the plot that tests it
        law = layout.equation_card(r"P^2 = a^3").scale(0.9)
        law.move_to(ax.c2p(0.75, 3.6))
        slow = 10 ** 1.5
        cap = layout.say(self, f"Third law: P squared equals a cubed. Ten times farther, {slow:.0f} times slower.",
                         hold=False)
        self.play(Create(ax), FadeIn(ticks), FadeIn(xl), FadeIn(yl), FadeIn(law[0]), Write(law[1]))
        self.play(Create(line), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.0)

        dots = VGroup()
        labels = VGroup()
        for j, b in enumerate(k3["bodies"]):
            p = ax.c2p(np.log10(b["a"]), np.log10(b["period_yr"]))
            dots.add(Dot(p, radius=0.07, color=P.GREEN))
            lbl = layout.label(b["name"], font_size=17, color=P.GREEN)
            if j == 0:
                lbl.next_to(p, RIGHT, buff=0.25).shift(UP * 0.22)
            elif j % 2 == 1:
                lbl.next_to(p, UP + LEFT, buff=0.06)
            else:
                lbl.next_to(p, DOWN + RIGHT, buff=0.06)
            labels.add(lbl)
        cap = layout.say(self, "Real bodies, from Earth out to Pluto, all sit on one line.", cap,
                         hold=False)
        self.play(FadeIn(dots, lag_ratio=0.2), FadeIn(labels, lag_ratio=0.2), run_time=2.0)
        timing.hold_to_read(self, cap, settle=0.0)

        p9 = k3["p9"]
        p9_dots = VGroup(*[Dot(ax.c2p(np.log10(o["a"]), np.log10(o["period_yr"])), radius=0.08,
                               color=P.BLUE) for o in p9])
        lo = min(o["period_yr"] for o in p9)
        hi = max(o["period_yr"] for o in p9)
        p9_lbl = layout.label("Planet9 estimates", font_size=17, color=P.BLUE)
        p9_lbl.next_to(p9_dots, LEFT, buff=0.25).shift(UP * 0.15)
        cap = layout.say(self, f"Planet9's published orbits: one lap takes {lo:,.0f} to {hi:,.0f} years.",
                         cap, hold=False)
        self.play(FadeIn(p9_dots, lag_ratio=0.3), FadeIn(p9_lbl), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.0)

        # how far round its orbit Planet Nine has moved since Newton
        deg = k3["p9_deg_since_principia"]
        Wc = np.array([4.3, 0.4, 0.0])
        R = 1.2
        ring = Circle(radius=R, color=P.BLUE, stroke_width=2).move_to(Wc).set_stroke(opacity=0.6)
        wedge = Sector(radius=R, angle=np.deg2rad(deg), start_angle=np.pi / 2, arc_center=Wc,
                       fill_opacity=0.75, stroke_width=0, color=P.BLUE)
        head = layout.label(f"since Newton, {k3['years_since_principia']:.0f} yr ago:", font_size=18)
        head.next_to(ring, UP, buff=0.3)
        foot = panel([
            (f"Planet9: {deg:.0f} degrees of one lap", P.BLUE),
            (f"Neptune: {k3['neptune_orbits_since_found']:.1f} laps since found", P.FG),
        ], anchor=ring.get_bottom(), font_size=18)
        foot.next_to(ring, DOWN, buff=0.3)
        cap = layout.say(self, "Since Newton's Principia, a Planet9 would barely have moved.",
                         cap, hold=False)
        self.play(Create(ring), FadeIn(head))
        self.play(Create(wedge), FadeIn(foot), run_time=1.5)
        timing.hold_to_read(self, cap, settle=0.3)
        self.play(FadeOut(cap), run_time=0.3)
        lo_k, hi_k = round(lo, -3), round(hi, -3)
        layout.show_takeaway(
            self, f"Far orbits are slow: one lap of Planet9 takes {lo_k:,.0f} to {hi_k:,.0f} years.",
            settle=1.5)
