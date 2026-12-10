"""Preface D -- How one eccentric planet sculpts the distant belt.

Scenes: P08Rings, P08Island, P08Herding.

All three use the coplanar, orbit-averaged (secular) model of Batygin & Brown
(2016) computed in crates/p9-anim-data/src/preface/d_mechanism.rs: Planet Nine
(10 Earth masses, a = 700 AU, e = 0.6) and the giant planets smeared into rings,
Hamilton's equations integrated for belt orbits. Planet Nine's perihelion points
along +x throughout, so an orbit's orientation on screen *is* its Δϖ.
"""
import numpy as np
from manim import (
    Arc,
    Arrow,
    Circle,
    Create,
    DOWN,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    GrowArrow,
    Indicate,
    LEFT,
    LaggedStart,
    Line,
    MathTex,
    Polygon,
    RIGHT,
    Scene,
    TracedPath,
    UP,
    VGroup,
    VMobject,
    ValueTracker,
    Write,
    always_redraw,
    rate_functions,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, stage, timing, widgets

u = stage.u


def _data():
    return dataio.section("preface")["d_mechanism"]


def _orbit(a, e, varpi, scale, sun, color, stroke_width=2.0, opacity=1.0):
    """A Kepler ellipse at true (linear) scale with the Sun-focus at ``sun``."""
    return orbits.ellipse_orbit(a * scale, e, color=color, varpi=varpi, stroke_width=stroke_width,
                                opacity=opacity).shift(sun)


def _neptune(sun, scale, d):
    return Circle(radius=d["neptune_a"] * scale, color=P.FG, stroke_width=1.5).move_to(sun)


def _key(text, color):
    """A legend row: a short line swatch in ``color`` and a label."""
    return VGroup(Line(LEFT * 0.2, RIGHT * 0.2, color=color, stroke_width=3),
                  layout.label(text, font_size=18, color=color)).arrange(RIGHT, buff=0.15)


class P08Rings(Scene):
    """Learning goal: averaged over its ~18,500-yr orbit, Planet Nine acts like a
    lopsided ring of mass; its pull on a belt orbit depends on the angle Δϖ
    between the two perihelia, and the slope of that dependence is a torque
    that changes the belt orbit's eccentricity."""

    def construct(self):
        d = _data()
        p9 = d["p9"]
        E = d["energy"]
        self.add(layout.scene_title("PREFACE 08", "Planet Nine's pull, averaged: a lopsided ring"))

        # ---- beat 1: the planet sweeps its orbit; average it into a ring -------
        sc = 0.0037
        sun_p = np.array([-2.55, -0.25, 0.0])
        sun = orbits.sun(radius=0.08).move_to(sun_p)
        nep = _neptune(sun_p, sc, d)
        p9_orb = _orbit(p9["a"], p9["e"], 0.0, sc, sun_p, P.BLUE, 2.4)
        p9_lbl = VGroup(
            layout.label("Planet Nine", font_size=20, color=P.BLUE, weight="BOLD"),
            layout.label(f"{p9['mass_earth']:.0f} Earth masses, a = {p9['a']:.0f} AU, e = {p9['e']:.1f}",
                         font_size=18, color=P.BLUE),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.08)
        p9_lbl.move_to(np.array([-6.75, 3.05, 0]), aligned_edge=UP + LEFT)
        nep_lbl = VGroup(layout.label("Sun and Neptune's orbit", font_size=18, color=P.FG),
                         layout.label("(tiny at this scale)", font_size=18, color=P.FG)
                         ).arrange(DOWN, aligned_edge=RIGHT, buff=0.08)
        nep_lbl.next_to(sun, DOWN, buff=0.25).align_to(sun, RIGHT)
        self.play(FadeIn(sun), Create(nep), FadeIn(nep_lbl), Create(p9_orb), FadeIn(p9_lbl), run_time=1.2)

        xs, ys = np.array(d["ring"]["x"]), np.array(d["ring"]["y"])
        ring_pts = [sun_p + sc * np.array([x, y, 0]) for x, y in zip(xs, ys)]
        ring_pts = ring_pts[::2]
        step = ValueTracker(0.0)
        n_ring = len(ring_pts)
        planet = always_redraw(lambda: Dot(ring_pts[int(step.get_value()) % n_ring], radius=0.09,
                                           color=P.BLUE))
        beads = always_redraw(lambda: VGroup(*[
            Dot(ring_pts[j], radius=0.06, color=P.BLUE).set_opacity(0.85)
            for j in range(min(int(step.get_value()) + 1, n_ring))]))
        cap = layout.say(self, f"One lap takes ~{p9['period_yr']:,.0f} years: fast near the Sun, "
                               "slow far out", hold=False)
        self.add(beads, planet)
        self.play(step.animate.set_value(n_ring - 1), run_time=5.0, rate_func=rate_functions.linear)
        cap = layout.say(self, "Averaged, the dots crowd far out: a lopsided ring, heavy far out", cap,
                         hold=False)
        self.play(FadeOut(planet), run_time=0.4)
        timing.hold_to_read(self, cap, settle=0.3)

        # ---- beat 2: a belt orbit, turned through every orientation ----------
        a_b, e_b = E["a"], E["e"]
        dw = ValueTracker(0.0)
        belt = always_redraw(lambda: _orbit(a_b, e_b, np.deg2rad(dw.get_value()), sc, sun_p, P.GREEN, 2.4))
        belt_apse = always_redraw(lambda: Arrow(
            sun_p, sun_p + sc * a_b * (1 - e_b) * 3.2 * u(np.deg2rad(dw.get_value())), buff=0,
            color=P.GREEN, stroke_width=4, tip_length=0.14))
        p9_apse = Arrow(sun_p, sun_p + 0.95 * RIGHT, buff=0, color=P.BLUE, stroke_width=4, tip_length=0.14)
        ang = always_redraw(lambda: Arc(radius=0.55, start_angle=0,
                                        angle=max(np.deg2rad(dw.get_value()), 1e-3),
                                        color=P.ORANGE, stroke_width=3).shift(sun_p))
        belt_lbl = layout.label(f"a belt orbit: a = {a_b:.0f} AU, e = {e_b:.1f}", font_size=18,
                                color=P.GREEN)
        belt_lbl.next_to(p9_lbl, DOWN, buff=0.15, aligned_edge=LEFT)
        dw_lbl = always_redraw(lambda: layout.label(
            f"Δϖ (orange arc) = {dw.get_value():.0f}°", font_size=18, color=P.ORANGE)
            .next_to(belt_lbl, DOWN, buff=0.12, aligned_edge=LEFT))

        dws = np.array(E["dvarpi_deg"])
        hs = np.array(E["h_norm"])
        tq = np.array(E["torque_norm"])
        ax1, _ = stage.plot_axes([0, 360, 90], [-1, 1, 1], 5.2, 1.6, np.array([3.9, 1.75, 0]), [], [])
        ax2, l2 = stage.plot_axes([0, 360, 90], [-1, 1, 1], 5.2, 1.6, np.array([3.9, -0.95, 0]),
                                  [(v, f"{v}°") for v in (0, 90, 180, 270, 360)], [], "Δϖ")
        h1 = VGroup(layout.label("interaction energy", font_size=18, color=P.FG),
                    layout.label("low", font_size=18, color=P.FG).next_to(ax1.c2p(0, -1), LEFT, 0.1),
                    layout.label("high", font_size=18, color=P.FG).next_to(ax1.c2p(0, 1), LEFT, 0.1))
        h1[0].next_to(ax1, UP, buff=0.1)
        h2 = VGroup(layout.label("torque on the belt orbit", font_size=18, color=P.FG),
                    layout.label("0", font_size=18, color=P.FG).next_to(ax2.c2p(0, 0), LEFT, 0.1))
        h2[0].next_to(ax2, UP, buff=0.1).align_to(ax2, LEFT)
        zero2 = DashedLine(ax2.c2p(0, 0), ax2.c2p(360, 0), color=P.MUTED, stroke_width=1.2)

        def partial(ax, ys, color):
            v = dw.get_value()
            m = dws <= v
            xx = np.append(dws[m], v)
            yy = np.append(ys[m], np.interp(v, dws, ys))
            return widgets.curve(ax, xx, yy, color=color, stroke_width=3.2)

        e_curve = always_redraw(lambda: partial(ax1, hs, P.ORANGE))
        e_dot = always_redraw(lambda: Dot(ax1.c2p(dw.get_value(), np.interp(dw.get_value(), dws, hs)),
                                          radius=0.07, color=P.ORANGE))

        cap = layout.say(self, "Smear a belt orbit the same way. Δϖ is the angle between perihelia",
                         cap, hold=False)
        self.play(Create(belt), GrowArrow(belt_apse), GrowArrow(p9_apse), FadeIn(belt_lbl),
                  FadeIn(ang), FadeIn(dw_lbl), FadeOut(nep_lbl), FadeOut(beads))
        self.remove(beads)
        timing.hold_to_read(self, cap, settle=0.2)
        cap = layout.say(self, "Turn it all the way round and add up every pull between the rings",
                         cap, hold=False)
        self.play(Create(ax1), FadeIn(h1), run_time=0.6)
        self.add(e_curve, e_dot)
        self.play(dw.animate.set_value(360.0), run_time=6.0, rate_func=rate_functions.linear)

        # the torque is minus the slope of that curve
        t_curve = always_redraw(lambda: partial(ax2, tq, P.ORANGE))
        t_dot = always_redraw(lambda: Dot(ax2.c2p(dw.get_value(), np.interp(dw.get_value(), dws, tq)),
                                          radius=0.07, color=P.ORANGE))
        self.remove(e_curve)
        self.add(partial(ax1, hs, P.ORANGE))
        dw.set_value(0.0)
        cap = layout.say(self, "Its slope is a torque: it pumps the belt orbit's eccentricity", cap,
                         hold=False)
        self.play(Create(ax2), FadeIn(l2), FadeIn(h2), Create(zero2), run_time=0.6)
        self.add(t_curve, t_dot)
        self.play(dw.animate.set_value(360.0), run_time=5.0, rate_func=rate_functions.linear)
        self.remove(t_curve)
        self.add(partial(ax2, tq, P.ORANGE))
        self.bring_to_front(t_dot)

        # anti-aligned: energy peaks, torque vanishes
        anti1 = DashedLine(ax1.c2p(180, -1), ax1.c2p(180, 1), color=P.BLUE, stroke_width=1.6)
        anti2 = DashedLine(ax2.c2p(180, -1), ax2.c2p(180, 1), color=P.BLUE, stroke_width=1.6)
        z0 = Dot(ax2.c2p(180, 0), radius=0.09, color=P.BLUE)
        cap = layout.say(self, "At 180°, anti-aligned, the energy peaks and the torque vanishes", cap,
                         hold=False)
        self.play(dw.animate.set_value(180.0), Create(anti1), Create(anti2), FadeIn(z0), run_time=1.5)
        timing.hold_to_read(self, cap, settle=0.2)

        # the spikes: where the belt orbit first touches Planet Nine's path
        w_x = float(dws[np.argmin(hs)])
        touch = VGroup(*[DashedLine(ax2.c2p(w, -1), ax2.c2p(w, 1), color=P.FG, stroke_width=1.6)
                         for w in (w_x, 360.0 - w_x)])
        touch_lbl = layout.label("orbits touch", font_size=18, color=P.FG)
        touch_lbl.next_to(ax2.c2p(360.0 - w_x, -0.6), LEFT, buff=0.12)
        cap = layout.say(self, "The spikes: at these angles the belt orbit touches Planet Nine's orbit",
                         cap, hold=False)
        self.play(dw.animate.set_value(w_x), Create(touch), FadeIn(touch_lbl), run_time=1.8)
        timing.hold_to_read(self, cap, settle=0.2)

        # ---- beat 3: the one equation that matters here -----------------------
        eq = MathTex(r"\frac{dG}{dt} = -\frac{\partial H}{\partial\,\Delta\varpi}", color=P.ORANGE)
        eq.scale(0.6).next_to(h2[0], RIGHT, buff=0.35)
        cap = layout.say(self, "G, the orbit's angular momentum, sets e: the torque changes e", cap,
                         hold=False)
        self.play(Write(eq), dw.animate.set_value(140.0), run_time=1.8)
        timing.hold_to_read(self, cap, eq, settle=0.2)
        stage.unsay(self, cap)
        layout.show_takeaway(
            self, "Planet Nine's averaged pull turns and reshapes belt orbits, set by Δϖ.",
            settle=1.5)


class P08Island(Scene):
    """Learning goal: follow the computed secular paths in the (Δϖ, e) plane:
    around Δϖ = 180° they close into an island, so a belt orbit there stays
    anti-aligned forever while its perihelion rises and falls."""

    def construct(self):
        d = _data()
        p9 = d["p9"]
        port = d["portrait"]
        a_b = port["a"]
        self.add(layout.scene_title("PREFACE 08", "The anti-aligned island"))

        # ---- right: the (Δϖ, e) map --------------------------------------------
        ax, ax_l = stage.plot_axes(
            [0, 360, 90], [0.3, 1, 0.1], 5.2, 4.1, np.array([3.45, 0.4, 0]),
            [(v, f"{v}°") for v in (0, 90, 180, 270, 360)],
            [(v, f"{v:.1f}") for v in (0.4, 0.6, 0.8, 1.0)],
            "orientation Δϖ", "eccentricity e")
        q_ticks = VGroup(*[
            layout.label(f"{q:.0f}", font_size=18, color=P.FG).next_to(ax.c2p(360, 1 - q / a_b), RIGHT,
                                                                       buff=0.1)
            for q in (30, 100, 200)])
        q_head = layout.label("q (AU)", font_size=18, color=P.FG).next_to(ax.c2p(360, 1.0), UP, buff=0.1)
        e_nep = port["e_neptune"]
        nep_band = Polygon(ax.c2p(0, e_nep), ax.c2p(360, e_nep), ax.c2p(360, 1), ax.c2p(0, 1),
                           stroke_width=0, color=P.RED).set_fill(P.RED, opacity=0.25)
        tag = layout.label(f"all belt orbits here: a = {a_b:.0f} AU", font_size=18, color=P.FG)
        tag.next_to(ax, UP, buff=0.12).shift(LEFT * 0.3)

        # ---- left: real space, true scale --------------------------------------
        sc = 0.003
        sun_p = np.array([-3.0, 0.2, 0.0])
        sun = orbits.sun(radius=0.08).move_to(sun_p)
        nep = _neptune(sun_p, sc, d)
        p9_orb = _orbit(p9["a"], p9["e"], 0.0, sc, sun_p, P.BLUE, 2.2)
        b9 = p9["a"] * np.sqrt(1 - p9["e"] ** 2)
        p9_lbl = layout.label("Planet Nine", font_size=18, color=P.BLUE)
        p9_lbl.next_to(sun_p + sc * np.array([-p9["a"] * p9["e"], b9, 0]), UP, buff=0.1)

        cap = layout.say(self, "Map each belt orbit by its orientation Δϖ and eccentricity e",
                         hold=False)
        self.play(FadeIn(sun), Create(nep), Create(p9_orb), FadeIn(p9_lbl),
                  Create(ax), FadeIn(ax_l), FadeIn(tag), FadeIn(q_ticks), FadeIn(q_head), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.2)
        cap = layout.say(self, "High e means a low perihelion q: the red band is inside Neptune's orbit",
                         cap, hold=False)
        self.play(FadeIn(nep_band))
        timing.hold_to_read(self, cap, settle=0.2)

        # ---- beat 2: follow one orbit ------------------------------------------
        tracks = port["tracks"]
        feat = next(t for t in tracks if t["kind"] == "libration" and t["start_deg"] == 180.0)
        tw = np.array(feat["dvarpi_deg"])
        te = np.array(feat["e"])
        tt = np.array(feat["t_myr"])
        last = len(tw) - 1
        k = ValueTracker(0.0)

        def state():
            # the track is one closed swing: later swings repeat it
            x = k.get_value()
            n, f = divmod(x, last)
            j = np.arange(len(tw))
            return (np.interp(f, j, tw), np.interp(f, j, te),
                    np.interp(f, j, tt) + n * feat["period_myr"])

        dot = always_redraw(lambda: Dot(ax.c2p(state()[0] % 360, state()[1]), radius=0.08, color=P.ORANGE))
        trail = TracedPath(dot.get_center, stroke_color=P.ORANGE, stroke_width=3)
        belt = always_redraw(lambda: _orbit(a_b, state()[1], np.deg2rad(state()[0]), sc, sun_p,
                                            P.GREEN, 2.4))
        peri = always_redraw(lambda: Dot(sun_p + sc * a_b * (1 - state()[1]) * u(np.deg2rad(state()[0])),
                                         radius=0.07, color=P.ORANGE))
        read = always_redraw(lambda: VGroup(
            layout.label(f"t = {state()[2]:,.0f} Myr", font_size=18, color=P.FG),
            layout.label(f"Δϖ = {state()[0] % 360:.0f}°", font_size=18, color=P.FG),
            layout.label(f"perihelion q = {a_b * (1 - state()[1]):.0f} AU", font_size=18, color=P.ORANGE),
        ).arrange(RIGHT, buff=0.35).move_to(np.array([-3.4, -2.35, 0])))
        cap = layout.say(self, "Follow one orbit, computed from Hamilton's equations", cap, hold=False)
        self.play(Create(belt), FadeIn(peri), FadeIn(dot), FadeIn(read))
        self.add(trail)
        cap = layout.say(self, "Its direction rocks back and forth about 180°, never getting away",
                         cap, hold=False)
        self.play(k.animate.set_value(last), run_time=8.0, rate_func=rate_functions.linear)
        orbits_per = feat["period_myr"] * 1e6 / p9["period_yr"]
        cap = layout.say(self, f"One swing: {feat['period_myr']:.0f} Myr, about "
                               f"{round(orbits_per, -3):,.0f} laps of Planet Nine", cap, hold=False)
        self.play(k.animate.set_value(1.5 * last), run_time=timing.reading_time(cap) + 0.4,
                  rate_func=rate_functions.linear)
        cap = layout.say(self, f"Its perihelion breathes from {feat['q_min']:.0f} to {feat['q_max']:.0f} AU, "
                               "far from Neptune", cap, hold=False)
        self.play(k.animate.set_value(2 * last), run_time=timing.reading_time(cap) + 0.4,
                  rate_func=rate_functions.linear)

        # ---- beat 3: the whole family of paths ----------------------------------
        def track_curve(t, color, width):
            pts = [ax.c2p(w % 360, e) for w, e in zip(t["dvarpi_deg"], t["e"])]
            # split where Δϖ wraps so circulating paths do not jump across the plot
            segs = [[pts[0]]]
            for p1, w0, w1 in zip(pts[1:], t["dvarpi_deg"][:-1], t["dvarpi_deg"][1:]):
                if int(w0 // 360) != int(w1 // 360):
                    segs.append([])
                segs[-1].append(p1)
            g = VGroup()
            for s in segs:
                if len(s) > 1:
                    seg = VMobject(color=color, stroke_width=width)
                    seg.set_points_as_corners(s)
                    g.add(seg)
            return g

        island = VGroup(*[track_curve(t, P.ORANGE, 2.4) for t in tracks
                          if t["kind"] == "libration" and t["start_deg"] == 180.0
                          and t["e0"] in (0.7, 0.76, 0.9)])
        circ = VGroup(*[track_curve(t, P.FG, 2.0) for t in tracks
                        if t["kind"] == "circulation" and t["e0"] >= 0.7])
        isl_lbl = layout.label("island: trapped", font_size=18, color=P.ORANGE)
        isl_lbl.move_to(ax.c2p(180, 0.52))
        circ_lbl = layout.label("circulating", font_size=18, color=P.FG)
        circ_lbl.move_to(ax.c2p(255, 0.37))
        cap = layout.say(self, "Every curve is one computed path. Around 180° they close into an island",
                         cap, hold=False)
        # the followed orbit keeps swinging (same pace as above) while the
        # family is drawn, so the left panel and readout never freeze
        pace = last / 8.0

        def swing(seconds, *anims):
            self.play(k.animate.set_value(k.get_value() + pace * seconds), *anims, run_time=seconds,
                      rate_func=rate_functions.linear)

        swing(2.5, LaggedStart(*[Create(c) for c in island], lag_ratio=0.3), FadeIn(isl_lbl))
        swing(timing.reading_time(cap) + 0.2)
        cap = layout.say(self, "Outside it, orbits circulate and their perihelia sink into Neptune's zone",
                         cap, hold=False)
        swing(2.5, LaggedStart(*[Create(c) for c in circ], lag_ratio=0.3), FadeIn(circ_lbl))
        swing(timing.reading_time(cap) + 0.2)
        cap = layout.say(self, "Neptune scatters those away. The trapped ones survive", cap, hold=False)
        swing(1.2, Indicate(nep_band, color=P.RED, scale_factor=1.0))
        swing(timing.reading_time(cap) - 0.4, island.animate.set_stroke(width=4))
        stage.unsay(self, cap)
        box = layout.takeaway("Orbits trapped around anti-alignment stay clustered, with perihelia lifted.")
        swing(0.6, FadeIn(box, shift=UP * 0.15))
        swing(timing.reading_time(box) + 1.2)


class P08Herding(Scene):
    """Learning goal: start a scattered disk pointing every which way and run
    the computed secular evolution for 4 Gyr: the survivors are the orbits
    trapped anti-aligned with Planet Nine, perihelia lifted; the real distant
    objects show the same pattern."""

    def construct(self):
        d = _data()
        p9 = d["p9"]
        sw = d["swarm"]
        parts = sw["particles"]
        tgrid = np.array(sw["t_myr"])
        n_t = len(tgrid)
        self.add(layout.scene_title("PREFACE 08", "Four billion years of herding"))

        # ---- left: real space ----------------------------------------------------
        a_lo, a_hi = min(p["a"] for p in parts), max(p["a"] for p in parts)
        # the largest aphelion any orbit reaches sets the scale, so nothing climbs
        # out of the stage
        q_max_all = max(max(p["a"] * (1 + e) for e in p["e"]) for p in parts)
        sun_p = np.array([-3.3, 0.15, 0.0])
        sc = 2.7 / max(q_max_all, p9["a"] * (1 + p9["e"]))
        sun = orbits.sun(radius=0.07).move_to(sun_p)
        nep = _neptune(sun_p, sc, d)
        p9_orb = _orbit(p9["a"], p9["e"], 0.0, sc, sun_p, P.BLUE, 2.6)
        legend = VGroup(_key("Planet Nine", P.BLUE), _key("belt orbits", P.GREEN)
                        ).arrange(DOWN, aligned_edge=LEFT, buff=0.12)
        legend.move_to(np.array([-6.75, 3.05, 0]), aligned_edge=UP + LEFT)

        clock = ValueTracker(0.0)

        def idx():
            return np.interp(clock.get_value(), tgrid, np.arange(n_t))

        def st(p):
            x = idx()
            return (np.interp(x, np.arange(n_t), p["dvarpi_deg"]), np.interp(x, np.arange(n_t), p["e"]))

        def fate(p):
            """alive / just removed (flash red) / gone."""
            r = p["removed_at"]
            if r is None or idx() < r:
                return "alive"
            return "flash" if idx() < r + 1.5 else "gone"

        def swarm():
            g = VGroup()
            for p in parts:
                f = fate(p)
                if f == "gone":
                    continue
                w, e = st(p) if f == "alive" else (p["dvarpi_deg"][p["removed_at"]], p["e"][p["removed_at"]])
                col, op = (P.GREEN, 0.55) if f == "alive" else (P.RED, 0.9)
                g.add(_orbit(p["a"], e, np.deg2rad(w), sc, sun_p, col, 1.3, op))
            return g

        swarm_m = always_redraw(swarm)

        # ---- right: every orbit as a dot in (Δϖ, q) -----------------------------
        ax, ax_l = stage.plot_axes(
            [0, 360, 90], [0, 250, 50], 5.0, 3.3, np.array([3.9, 0.85, 0]),
            [(v, f"{v}°") for v in (0, 90, 180, 270, 360)],
            [(v, f"{v}") for v in (0, 50, 100, 150, 200, 250)],
            "orientation Δϖ", "perihelion q (AU)")
        band = Polygon(ax.c2p(0, 0), ax.c2p(360, 0), ax.c2p(360, sw["q_neptune"]), ax.c2p(0, sw["q_neptune"]),
                       stroke_width=0).set_fill(P.RED, opacity=0.3)
        band_lbl = layout.label("inside Neptune", font_size=18, color=P.RED)
        band_lbl.next_to(ax.c2p(360, sw["q_neptune"] / 2), LEFT, buff=0.1)

        def dots():
            g = VGroup()
            for p in parts:
                f = fate(p)
                if f == "gone":
                    continue
                if f == "alive":
                    w, e = st(p)
                    q = min(p["a"] * (1 - e), 249.0)
                    g.add(Dot(ax.c2p(w % 360, q), radius=0.06, color=P.GREEN))
                else:
                    r = p["removed_at"]
                    g.add(Dot(ax.c2p(p["dvarpi_deg"][r] % 360, max(p["a"] * (1 - p["e"][r]), 2.0)),
                              radius=0.06, color=P.RED))
            return g

        dots_m = always_redraw(dots)

        def alive_n():
            return sum(1 for p in parts if fate(p) == "alive")

        read = always_redraw(lambda: VGroup(
            layout.label(f"t = {clock.get_value():,.0f} Myr", font_size=20, color=P.FG),
            layout.label(f"orbits left: {alive_n()} of {len(parts)}", font_size=20, color=P.GREEN),
        ).arrange(RIGHT, buff=0.5).move_to(np.array([3.9, -1.95, 0])))
        note = layout.label(f"flat, orbit-averaged model; Neptune removes q < {sw['q_neptune']:.0f} AU",
                            font_size=17, color=P.FG)
        note.move_to(np.array([3.9, -2.4, 0]))

        cap = layout.say(self, f"A scattered disk: {len(parts)} orbits, a = {a_lo:.0f} to {a_hi:.0f} AU, "
                               "pointing every which way", hold=False)
        self.play(FadeIn(sun), Create(nep), Create(p9_orb), FadeIn(legend), FadeIn(note),
                  Create(ax), FadeIn(ax_l), FadeIn(band), FadeIn(band_lbl), run_time=1.0)
        self.play(FadeIn(swarm_m), FadeIn(dots_m), FadeIn(read), run_time=0.8)
        timing.hold_to_read(self, cap, settle=0.2)

        cap = layout.say(self, "Run the computed evolution: orbits that reach Neptune are scattered (red)",
                         cap, hold=False)
        self.play(clock.animate.set_value(800.0), run_time=9.0, rate_func=rate_functions.linear)
        cap = layout.say(self, "The survivors rock about Δϖ = 180°, opposite Planet Nine's perihelion",
                         cap, hold=False)
        self.play(clock.animate.set_value(tgrid[-1]), run_time=7.0, rate_func=rate_functions.linear)

        rb = sw["r_bar"][-1]
        mdw = sw["mean_dvarpi_deg"][-1]
        facts = VGroup(
            layout.label(f"clustering R̄ = {rb:.2f}, centred at Δϖ = {mdw:.0f}°", font_size=18,
                         color=P.ORANGE),
            layout.label(f"median perihelion: {sw['median_q_start']:.0f} AU → {sw['median_q_end']:.0f} AU",
                         font_size=18, color=P.ORANGE),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.12).move_to(np.array([3.9, -2.1, 0]))
        cap = layout.say(self, "Clustered opposite Planet Nine, with perihelia lifted off Neptune",
                         cap, hold=False)
        read.clear_updaters()
        centre = DashedLine(ax.c2p(mdw % 360, 0), ax.c2p(mdw % 360, 250), color=P.ORANGE, stroke_width=2)
        self.play(FadeOut(read), FadeOut(note), FadeIn(facts))
        self.play(Create(centre), run_time=2.0)
        timing.hold_to_read(self, cap, facts, settle=0.0, extra=-2.0)

        # the real distant objects, measured against this Planet Nine
        real = VGroup(*[
            Arrow(sun_p, sun_p + 1.6 * u(np.deg2rad(w)), buff=0, color=P.GREEN, stroke_width=4,
                  tip_length=0.15)
            for w in d["etno_dvarpi_deg"]])
        real_key = _key("real distant objects (arrows)", P.GREEN).next_to(legend, DOWN, buff=0.12,
                                                                          aligned_edge=LEFT)
        cap = layout.say(self, "Now the ten real distant objects, measured from this Planet Nine",
                         cap, hold=False)
        swarm_m.clear_updaters()
        dots_m.clear_updaters()
        self.play(swarm_m.animate.set_stroke(opacity=0.2), FadeIn(real_key),
                  LaggedStart(*[GrowArrow(r) for r in real], lag_ratio=0.1), run_time=1.8)
        timing.hold_to_read(self, cap, settle=0.2)
        cap = layout.say(self, f"They cluster too (R̄ = {d['etno_r_bar']:.2f}): the pattern "
                               "Planet Nine was proposed for", cap, settle=0.3)
        stage.unsay(self, cap)
        layout.show_takeaway(
            self, "An eccentric Planet Nine traps belt orbits anti-aligned: the clustering clue.",
            settle=1.5)
