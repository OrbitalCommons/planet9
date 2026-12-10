"""Anderson & Kaib (2021) -- a distant planet in the detached belt's inclinations.

The paper's N-body formation models find that, with eight planets, distant
detached orbits are made only by Kozai cycles inside Neptune's resonances,
which never leave them below i ~ 20 degrees; a ninth planet adds a
low-inclination detached group. The reproduction crate
(p9-2021-detached-inclinations) does not run those formation models; it
computes the secular tug of war over the orbit planes -- the giant planets
against an inclined Planet Nine -- and the forced tilt of the belt's midplane
that results (anim.json -> papers -> p9-2021-detached-inclinations). The scene
shows only what the crate computes: the crossover, the warped midplane, and the
inclination histograms of its seeded linear-secular population with and
without Planet Nine (inclination_distribution), labelled on screen as the
reproduction's model. The paper's 20-degree floor is drawn as the paper's; the
reduced model does not reproduce it, and the scene says so.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    DashedLine,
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
from p9_manim import dataio, layout, orbits, paper, plot

CRATE = "p9-2021-detached-inclinations"


class DetachedInclinations2021(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        cv = d["curve"]
        a = np.array([c["a_au"] for c in cv])
        gp = np.array([c["giant_period_myr"] for c in cv])
        p9p = np.array([c["p9_period_myr"] for c in cv])
        forced = np.array([c["forced_deg"] for c in cv])
        i9 = d["p9"]["i_deg"]
        ae = d["a_equal_au"]
        a0, a1 = float(a[0]), float(a[-1])
        self.add(paper.scene_header(CRATE))

        # 1. who turns the orbit planes: the giant planets or Planet Nine
        t_lo, t_hi = 100.0, 5000.0
        pl = plot.Plot([a0, a1], [t_lo, t_hi], np.arange(a1, a0, -100)[::-1],
                       [100, 300, 1000, 3000], "orbit size a (AU)",
                       "time to turn the plane once (million years)", width=8.0, height=4.0,
                       centre=(-1.3, 0.45), y_log=True)
        g_curve = pl.curve(a, gp, P.FG, stroke_width=3.5)
        p_curve = pl.curve(a, p9p, P.BLUE, stroke_width=3.5)
        g_l = layout.label("giant planets", font_size=19).next_to(
            pl.p(a1, gp[-1]), RIGHT, buff=0.2)
        p_l = layout.label("Planet Nine", font_size=19, color=P.BLUE).next_to(
            pl.p(a1, p9p[-1]), RIGHT, buff=0.2)
        where = ValueTracker(a0)
        g_dot = always_redraw(lambda: Dot(
            pl.p(where.get_value(), np.interp(where.get_value(), a, gp)), radius=0.09,
            color=P.FG).set_z_index(5))
        p_dot = always_redraw(lambda: Dot(
            pl.p(where.get_value(), np.interp(where.get_value(), a, p9p)), radius=0.09,
            color=P.BLUE).set_z_index(5))
        self.play(FadeIn(pl), run_time=0.8)
        cap = layout.say(self, "Two pulls slowly turn the plane of a distant orbit.",
                         hold=False)
        self.play(Create(g_curve), FadeIn(g_l), run_time=1.6)
        self.play(Create(p_curve), FadeIn(p_l), run_time=1.6)
        self.add(g_dot, p_dot)
        cap = layout.say(self, "Far out, the giant planets' pull slows and Planet Nine's "
                         "speeds up.", cap, hold=False)
        self.play(where.animate.set_value(a1), run_time=5.0, rate_func=linear)
        for m in (g_dot, p_dot):
            m.clear_updaters()
        mark = pl.vline(ae, P.ORANGE, stroke_width=2.5)
        mark_l = layout.label(f"{ae:.0f} AU", font_size=19, color=P.ORANGE, weight="BOLD")
        mark_l.next_to(pl.p(ae, t_lo * 1.6), RIGHT, buff=0.15)
        near = pl.band(a0, ae, t_lo, t_hi, P.FG, opacity=0.07)
        far = pl.band(ae, a1, t_lo, t_hi, P.BLUE, opacity=0.13)
        top = pl.p(a0, t_hi)[1] + 0.28
        near_l = layout.label("giant planets win", font_size=19)
        near_l.move_to([pl.p((a0 + ae) / 2, t_lo)[0], top, 0])
        far_l = layout.label("Planet Nine wins", font_size=19, color=P.BLUE)
        far_l.move_to([pl.p((ae + a1) / 2, t_lo)[0], top, 0])
        cap = layout.say(self, f"The faster pull wins. They trade places near {ae:.0f} AU.",
                         cap, hold=False)
        self.play(Create(mark), FadeIn(mark_l), run_time=0.9)
        self.play(FadeIn(near), FadeIn(near_l), run_time=0.8)
        self.play(FadeIn(far), FadeIn(far_l), run_time=0.8)
        self.wait(1.4)

        # 2. the belt's midplane bends toward Planet Nine
        origin = np.array([-5.6, -1.7, 0])
        sx = 10.0 / a1
        sun = orbits.sun(radius=0.12).move_to(origin)
        ecl = DashedLine(origin, origin + RIGHT * 10.7, color=P.ORANGE, stroke_width=2.5)
        ecl_l = layout.label("the planets' plane", font_size=18, color=P.ORANGE)
        ecl_l.move_to([5.4, -1.35, 0])
        th9 = np.deg2rad(i9)
        u9 = np.array([np.cos(th9), np.sin(th9), 0])
        p9_line = DashedLine(origin, origin + 10.6 * u9, color=P.BLUE, stroke_width=2.5)
        p9_l = layout.label(f"Planet Nine's plane, tilted {i9:.0f}°", font_size=18,
                            color=P.BLUE)
        p9_l.rotate(th9).move_to(origin + 7.0 * u9 + 0.3 * np.array([-u9[1], u9[0], 0]))
        dist = VGroup()
        for av in (a0, ae, a1):
            x = origin + sx * av * RIGHT
            dist.add(Line(x + DOWN * 0.08, x + UP * 0.08, color=P.SUBTLE, stroke_width=2))
            dist.add(layout.label(f"{av:.0f} AU", font_size=17, color=P.SUBTLE)
                     .next_to(x, DOWN, buff=0.18))
        reach = ValueTracker(a0)

        def tick_at(ak, fk):
            th = np.deg2rad(fk)
            u = np.array([np.cos(th), np.sin(th), 0])
            c = origin + sx * ak * u
            return Line(c - 0.2 * u, c + 0.2 * u, color=P.GREEN, stroke_width=6)

        def warp():
            return VGroup(*[tick_at(ak, fk) for ak, fk in zip(a[::4], forced[::4])
                            if ak <= reach.get_value()])

        belt = always_redraw(warp)
        readout = always_redraw(lambda: layout.label(
            f"at {reach.get_value():.0f} AU the belt's plane tilts "
            f"{np.interp(reach.get_value(), a, forced):.1f}°", font_size=22,
            color=P.GREEN, weight="BOLD").move_to([-6.3, 2.6, 0], aligned_edge=LEFT))
        self.play(FadeOut(VGroup(pl, g_curve, p_curve, g_l, p_l, g_dot, p_dot, mark, mark_l,
                                 near, far, near_l, far_l)),
                  FadeIn(sun), Create(ecl), FadeIn(ecl_l), FadeIn(dist), Create(p9_line),
                  run_time=1.2)
        cap = layout.say(self, "Now look at the belt edge-on. Planet Nine's orbit is tilted.",
                         cap, hold=False)
        self.play(FadeIn(p9_l), run_time=0.8)
        self.play(Indicate(p9_l, color=P.BLUE, scale_factor=1.08), run_time=1.4)
        self.wait(0.6)
        self.add(belt, readout)
        cap = layout.say(self, "Green shows the plane the belt settles into at each distance.",
                         cap, hold=False)
        self.play(reach.animate.set_value(a1), run_time=6.0, rate_func=linear)
        for m in (belt, readout):
            m.clear_updaters()
        cross = Line(origin + sx * ae * RIGHT,
                     origin + sx * ae * RIGHT + UP * (sx * ae * np.tan(th9) - 0.1),
                     color=P.ORANGE, stroke_width=2).set_opacity(0.7)
        cap = layout.say(self, f"Past {ae:.0f} AU the belt leans toward Planet Nine's plane.",
                         cap, hold=False)
        self.play(Create(cross), run_time=0.9)
        self.play(belt.animate.set_stroke(width=9), run_time=0.7)
        self.play(belt.animate.set_stroke(width=6), run_time=0.7)
        self.wait(0.8)

        # 3. the tilts of a model belt, without and with Planet Nine
        dist_i = d["inclination_distribution"]
        edges = np.array(dist_i["edges_deg"])
        no9, with9 = dist_i["without_p9"], dist_i["with_p9"]
        c_no9, c_with9 = np.array(no9["counts"]), np.array(with9["counts"])
        floor = d["floor_deg"]
        i_top = 10.0 * np.ceil(edges[1:][(c_no9 + c_with9) > 0].max() / 10.0)
        n_top = 100.0 * np.ceil(max(c_no9.max(), c_with9.max()) / 100.0)
        pl3 = plot.Plot([0, i_top], [0, n_top], np.arange(0, i_top + 1, 10),
                        np.arange(0, n_top + 1, 100), "tilt of the orbit (degrees)",
                        f"orbits per {edges[1] - edges[0]:.0f}°", width=6.6, height=4.0,
                        centre=(-2.6, 0.45))
        steps = np.repeat(edges, 2)[1:-1]
        h_no9 = pl3.curve(steps, np.repeat(c_no9, 2), P.FG, stroke_width=3)
        h_with9 = pl3.curve(steps, np.repeat(c_with9, 2), P.BLUE, stroke_width=3)
        floor_line = pl3.vline(floor, P.SUBTLE, stroke_width=2.5)
        floor_l = layout.label(f"paper: {floor:.0f}° floor", font_size=18, color=P.SUBTLE)
        floor_l.next_to(pl3.p(floor, n_top), UP, buff=0.12)

        def tally(title, s, color):
            return VGroup(
                layout.label(title, font_size=19, color=color, weight="BOLD"),
                layout.label(f"mean tilt {s['mean_deg']:.1f}°, spread "
                             f"{s['dispersion_deg']:.1f}°", font_size=18, color=color),
                layout.label(f"{100 * s['fraction_above_floor']:.0f}% above {floor:.0f}°",
                             font_size=18, color=color),
            ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)

        t_no9 = tally("without Planet Nine", no9, P.FG)
        t_with9 = tally("with Planet Nine", with9, P.BLUE)
        a_from, a_to = dist_i["a_range_au"]
        model_l = VGroup(
            layout.label("our model, not the paper's:", font_size=17, color=P.SUBTLE),
            layout.label(dist_i["model"], font_size=17, color=P.SUBTLE),
            layout.label(f"{dist_i['n']} orbits, {a_from:.0f} to {a_to:.0f} AU",
                         font_size=17, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.08, aligned_edge=LEFT)
        side = VGroup(t_no9, t_with9, model_l).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        side.move_to([1.5, 0.45, 0], aligned_edge=LEFT)
        self.play(FadeOut(VGroup(sun, ecl, ecl_l, dist, p9_line, p9_l, belt, readout,
                                 cross)), FadeIn(pl3), FadeIn(model_l), run_time=1.0)
        cap = layout.say(self, f"Count the tilts of {dist_i['n']} model orbits, first "
                         "with no Planet Nine.", cap, hold=False)
        self.play(Create(h_no9), FadeIn(t_no9), run_time=2.0)
        self.wait(0.8)
        cap = layout.say(self, "Add Planet Nine and the same orbits tilt further.", cap,
                         hold=False)
        self.play(Create(h_with9), FadeIn(t_with9), run_time=2.0)
        self.wait(0.8)
        cap = layout.say(self, f"The paper finds no eight-planet orbits below {floor:.0f}°. "
                         "This simple model has many.", cap, hold=False)
        self.play(Create(floor_line), FadeIn(floor_l), run_time=0.9)
        self.play(Indicate(t_no9[2], color=P.FG, scale_factor=1.1), run_time=1.2)
        self.wait(1.0)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Beyond about {ae:.0f} AU, Planet Nine sets the orbit planes.", settle=1.0)
