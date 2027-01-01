"""Preface C -- The clue and the dynamics: clustering, precession, resonance.

Scenes: P05Clustering, P06Precession, P07Resonance.

Every number and curve comes from ``anim.json -> preface -> c_dynamics``
(crates/p9-anim-data/src/preface/c_dynamics.rs).
"""
import numpy as np
from manim import (
    Arrow,
    ORIGIN,
    Circle,
    Create,
    DOWN,
    DashedLine,
    DashedVMobject,
    DecimalNumber,
    Dot,
    FadeIn,
    FadeOut,
    GrowArrow,
    GrowFromCenter,
    LEFT,
    LaggedStart,
    Line,
    MathTex,
    RIGHT,
    Scene,
    Transform,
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
    return dataio.section("preface")["c_dynamics"]


def _mapped_orbit(a, e, varpi, k, center, color, stroke_width=2.0, opacity=0.9, n=260):
    """A Kepler orbit drawn with radius compressed as k*sqrt(r): the true
    direction of every point (so the perihelion direction) is preserved."""
    pts = []
    for nu in np.linspace(-np.pi, np.pi, n):
        r = a * (1 - e * e) / (1 + e * np.cos(nu))
        pts.append(center + k * np.sqrt(r) * u(nu + varpi))
    m = VMobject(color=color, stroke_width=stroke_width)
    m.set_points_as_corners(pts)
    return m.set_stroke(opacity=opacity)


def _chain(angles, length, start, color, stroke_width=3.0, center=None):
    """Unit vectors laid head to tail from ``start`` (or, with ``center``,
    shifted so the whole walk is centred there); returns (arrows, start, end)."""
    pts = [np.array(start, dtype=float)]
    for ang in angles:
        pts.append(pts[-1] + length * u(ang))
    pts = np.array(pts)
    if center is not None:
        mid = 0.5 * (pts.min(axis=0) + pts.max(axis=0))
        pts = pts + (np.array(center, dtype=float) - mid)
    g = VGroup(*[
        Arrow(p, q, buff=0, color=color, stroke_width=stroke_width,
              max_tip_length_to_length_ratio=0.3, tip_length=0.13)
        for p, q in zip(pts[:-1], pts[1:])
    ])
    return g, pts[0], pts[-1]


def _swatch_row(text, color, circle=False):
    """A legend row: a small line (or ring) swatch and a label."""
    if circle:
        sw = Circle(radius=0.12, color=color, stroke_width=1.8)
    else:
        sw = Line(LEFT * 0.2, RIGHT * 0.2, color=color, stroke_width=3)
    return VGroup(sw, layout.label(text, font_size=18, color=P.FG)).arrange(RIGHT, buff=0.15)


class P05Clustering(Scene):
    """Learning goal: the distant orbits point the same way, and ten random
    directions provide the explicit uniform-angle control."""

    def construct(self):
        d = _data()["clustering"]
        a_nep = _data()["resonance"]["neptune"]["a"]
        objs = d["objects"]
        n = len(objs)
        self.add(layout.scene_title("PREFACE 05", "The clue: distant orbits point the same way"))

        # ---- beat 1: the real orbits, seen from above -----------------------
        C = np.array([-3.4, 0.25, 0.0])
        k = 2.6 / np.sqrt(max(o["a"] * (1 + o["e"]) for o in objs))
        sun = orbits.sun(radius=0.09).move_to(C)
        nep = Circle(radius=k * np.sqrt(a_nep), color=P.FG, stroke_width=1.6).move_to(C)
        nep.set_stroke(opacity=0.8)
        legend = VGroup(
            _swatch_row(f"Neptune's orbit, {a_nep:.0f} AU", P.FG, circle=True),
            layout.label("distance from the Sun drawn as √r", font_size=18, color=P.FG),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.15)
        legend.move_to(np.array([-6.75, 3.05, 0]), aligned_edge=UP + LEFT)
        self.play(FadeIn(sun), Create(nep), FadeIn(legend), run_time=0.8)

        cap = layout.say(self, f"The {n} Brown reference orbits, seen from above", hold=False)
        orbs = VGroup(*[
            _mapped_orbit(o["a"], o["e"], np.deg2rad(o["varpi_deg"]), k, C, P.GREEN, 1.8, 0.75)
            for o in objs
        ])
        self.play(LaggedStart(*[Create(o) for o in orbs], lag_ratio=0.3), run_time=3.5)

        peri = VGroup(*[
            Dot(C + k * np.sqrt(o["q"]) * u(np.deg2rad(o["varpi_deg"])), radius=0.06, color=P.GREEN)
            for o in objs
        ])
        cap = layout.say(self, "Mark each perihelion: nearly all sit on one side of the Sun", cap,
                         hold=False)
        self.play(LaggedStart(*[GrowFromCenter(p) for p in peri], lag_ratio=0.1), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0.3)

        # ---- beat 2: keep only the direction ϖ -------------------------------
        R = 2.3
        varpis = [np.deg2rad(o["varpi_deg"]) for o in objs]
        dial = VGroup(*[
            Arrow(C, C + R * u(v), buff=0, color=P.GREEN, stroke_width=3, tip_length=0.16)
            for v in varpis
        ])
        dial_ring = Circle(radius=R, color=P.MUTED, stroke_width=1).move_to(C).set_stroke(opacity=0.5)
        cap = layout.say(self, "Keep only the direction each orbit points: its longitude ϖ", cap,
                         hold=False)
        self.play(orbs.animate.set_stroke(opacity=0.15), FadeOut(peri), FadeOut(legend), FadeOut(nep),
                  Create(dial_ring), LaggedStart(*[GrowArrow(a) for a in dial], lag_ratio=0.08),
                  run_time=1.8)
        timing.hold_to_read(self, cap, settle=0.2)
        left_head = layout.label("real distant orbits", font_size=18, color=P.GREEN)
        left_head.move_to(np.array([-3.4, 2.9, 0]))

        # ---- beat 3: head to tail ---------------------------------------------
        L = 0.45
        mid = np.array([3.0, 0.1, 0.0])
        chain, S, end = _chain(varpis, L, ORIGIN, P.GREEN, 3.0, center=mid)
        right_head = layout.label("add the arrows head to tail", font_size=18, color=P.FG)
        right_head.move_to(np.array([3.6, 2.9, 0]))
        cap = layout.say(self, "Lay the arrows head to tail: aligned arrows travel far", cap, hold=False)
        self.play(FadeOut(orbs), FadeIn(left_head), FadeIn(right_head), run_time=0.6)
        copies = [dial[i].copy() for i in range(n)]
        self.play(LaggedStart(*[Transform(copies[i], chain[i]) for i in range(n)],
                              lag_ratio=0.25), run_time=3.0)
        self.remove(*copies)
        self.add(chain)
        res = Arrow(S, end, buff=0, color=P.GREEN, stroke_width=6, tip_length=0.22)
        self.play(GrowArrow(res), run_time=0.7)
        rbar = MathTex(r"\bar R = \frac{\text{length}}{N} = " + f"{d['r_bar']:.2f}", color=P.GREEN)
        rbar.scale(0.75).move_to(np.array([5.2, -1.2, 0]))
        scale_lbl = layout.label("0 = scattered, 1 = perfectly aligned", font_size=18, color=P.FG)
        scale_lbl.next_to(rbar, DOWN, buff=0.2).align_to(rbar, RIGHT)
        self.play(Write(rbar), FadeIn(scale_lbl))
        timing.hold_to_read(self, scale_lbl, settle=0.5)

        # ---- beat 4: random skies ---------------------------------------------
        ghost = VGroup(chain, res)
        cap = layout.say(self, "Random directions wander back and forth and rarely get far", cap,
                         hold=False)
        self.play(ghost.animate.set_opacity(0.18), FadeOut(rbar), FadeOut(scale_lbl), run_time=0.5)
        prev = None
        for i, ex in enumerate(d["random_examples"]):
            angs = np.deg2rad(ex["varpi_deg"])
            ch, s0, en = _chain(angs, L, ORIGIN, P.RED, 2.5, center=mid)
            rr = Arrow(s0, en, buff=0, color=P.RED, stroke_width=5, tip_length=0.18)
            head = layout.label(f"random sky {i + 1}", font_size=18, color=P.RED).move_to(right_head)
            val = MathTex(rf"\bar R = {ex['r_bar']:.2f}", color=P.RED).scale(0.75)
            val.move_to(np.array([5.2, -1.2, 0]))
            grp = VGroup(ch, rr, val)
            outs = [FadeOut(prev)] if prev is not None else []
            self.play(*outs, FadeOut(right_head), FadeIn(head),
                      LaggedStart(*[GrowArrow(a) for a in ch], lag_ratio=0.15), run_time=1.3)
            right_head = head
            self.play(GrowArrow(rr), FadeIn(val), run_time=0.5)
            self.wait(0.6)
            prev = grp

        # ---- beat 5: how often does chance do this well? ----------------------
        hist = np.array(d["mc_hist"], dtype=float)
        pct = 100.0 * hist / d["mc_trials"]
        edges = np.linspace(0, 1, len(hist) + 1)
        ax, ax_lbls = stage.plot_axes(
            [0, 1, 0.2], [0, 8, 2], 5.2, 3.2, np.array([3.75, 0.62, 0]),
            [(v, f"{v:.1f}") for v in (0, 0.2, 0.4, 0.6, 0.8, 1.0)],
            [(v, f"{v}%") for v in (0, 2, 4, 6, 8)],
            f"R̄ of {n} random directions", "share of random skies")
        cut = int(np.floor(d["r_bar"] * len(hist)))
        bars_lo = widgets.histogram(ax, edges[:cut + 1], pct[:cut], color=P.RED, opacity=0.35)
        bars_hi = widgets.histogram(ax, edges[cut:], pct[cut:], color=P.RED, opacity=0.95)
        mark = DashedLine(ax.c2p(d["r_bar"], 0), ax.c2p(d["r_bar"], 7.6), color=P.GREEN, stroke_width=3)
        mark_lbl = MathTex(rf"\bar R_{{\rm real}} = {d['r_bar']:.2f}", color=P.GREEN).scale(0.6)
        mark_lbl.next_to(mark.get_end(), RIGHT, buff=0.08)
        head = layout.label(f"{d['mc_trials']:,} random skies of {n} orbits", font_size=18, color=P.FG)
        head.move_to(np.array([3.6, 2.9, 0]))
        cap = layout.say(self, f"Repeat {d['mc_trials']:,} times and record R̄ for each random sky",
                         cap, hold=False)
        self.play(FadeOut(prev), FadeOut(ghost), FadeOut(right_head), FadeIn(head), Create(ax),
                  FadeIn(ax_lbls))
        self.play(LaggedStart(*[GrowFromCenter(b) for b in bars_lo], lag_ratio=0.05),
                  LaggedStart(*[GrowFromCenter(b) for b in bars_hi], lag_ratio=0.05), run_time=2.0)
        self.play(Create(mark), FadeIn(mark_lbl), run_time=0.8)

        frac = d["mc_frac_beat"]
        readout = layout.label(f"as aligned as the real ones: {100 * frac:.1f}%  (1 in {1 / frac:.0f})",
                               font_size=20, color=P.FG)
        readout.move_to(np.array([3.4, -1.98, 0]))
        rayleigh = layout.label(f"Rayleigh test agrees: p = {d['rayleigh_p']:.3f}", font_size=18,
                                color=P.FG)
        rayleigh.next_to(readout, DOWN, buff=0.12)
        cap = layout.say(self, "Only the orange bars beat the real orbits", cap, hold=False)
        self.play(bars_hi.animate.set_fill(P.ORANGE, opacity=1).set_stroke(P.ORANGE),
                  FadeIn(readout), FadeIn(rayleigh), run_time=0.8)
        timing.hold_to_read(self, readout, rayleigh, settle=0.5)
        cap = layout.say(self, "Caveat: this assumes surveys looked everywhere equally (Preface 11)",
                         cap, settle=0.3)
        stage.unsay(self, cap)
        layout.show_takeaway(
            self, f"Ten orbits sharing a direction happens by chance only "
                  f"~{100 * frac:.0f}% of the time.", settle=1.5)


class P06Precession(Scene):
    """Learning goal: the giant planets make every distant orbit precess, at
    a rate set by its own a and e, so an alignment left alone is erased within
    a few hundred Myr."""

    def construct(self):
        d = _data()["precession"]
        self.add(layout.scene_title("PREFACE 06", "Orbits turn: the giant planets make them precess"))

        # ---- beat 1: giants blur into rings; a distant orbit's apse creeps ------
        C = np.array([-3.3, 0.1, 0.0])
        sed = d["objects"][0]
        a_s, e_s = sed["a"], sed["e"]
        k = 2.3 / np.sqrt(a_s * (1 + e_s))
        giants = d["giants"]
        a_jup, a_out = giants[0][1], giants[-1][1]
        kz = 2.2 / a_out  # zoomed-in, linear view of the giant planets
        sun = orbits.sun(radius=0.09).move_to(C)
        self.add(sun)
        rings = VGroup(*[Circle(radius=kz * ag, color=P.FG, stroke_width=1.4).move_to(C)
                         .set_stroke(opacity=0.55) for _, ag in giants])
        tt = ValueTracker(0.0)
        dots = VGroup(*[
            always_redraw(lambda ag=ag, ph=j: Dot(
                C + kz * ag * u(ph * 1.7 + 2 * np.pi * tt.get_value() * (a_jup / ag) ** 1.5),
                radius=0.07, color=P.FG))
            for j, (_, ag) in enumerate(giants)
        ])
        names = layout.label(", ".join(nm for nm, _ in giants), font_size=18, color=P.FG)
        names.next_to(C + kz * a_out * DOWN, DOWN, buff=0.15)
        cap = layout.say(self, "The four giant planets circle the Sun again and again", hold=False)
        self.play(Create(rings), FadeIn(dots), FadeIn(names), run_time=0.8)
        self.play(tt.animate.set_value(1.6), run_time=2.4, rate_func=rate_functions.linear)
        blur = VGroup(*[Circle(radius=kz * ag, color=P.ORANGE, stroke_width=9).move_to(C)
                        .set_stroke(opacity=0.45) for _, ag in giants])
        cap = layout.say(self, "Over millions of years they act like rings of extra mass", cap,
                         hold=False)
        self.play(FadeOut(dots), Transform(rings, blur), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.2)

        # A Sedna-shaped orbit whose apse creeps forward each lap (sped up).
        small = VGroup(*[Circle(radius=k * np.sqrt(ag), color=P.ORANGE, stroke_width=6).move_to(C)
                         .set_stroke(opacity=0.45) for _, ag in giants])
        zoom = layout.label("zoomed out: distance drawn as √r", font_size=18, color=P.FG)
        zoom.move_to(np.array([-6.75, 2.95, 0]), aligned_edge=LEFT)
        lap = ValueTracker(0.0)
        v0 = np.deg2rad(30.0)
        creep = np.deg2rad(22.0)  # per lap, for display only

        def body_pos():
            t = lap.get_value()
            nu = orbits.nu_from_mean_anomaly(e_s, 2 * np.pi * t)
            r = a_s * (1 - e_s ** 2) / (1 + e_s * np.cos(nu))
            return C + k * np.sqrt(r) * u(nu + v0 + creep * t)

        live = always_redraw(lambda: _mapped_orbit(a_s, e_s, v0 + creep * lap.get_value(), k, C,
                                                   P.GREEN, 2.4, 0.95))
        body = always_redraw(lambda: Dot(body_pos(), radius=0.07, color=P.GREEN))
        apse = always_redraw(lambda: Arrow(
            C, C + k * np.sqrt(a_s * (1 - e_s)) * 2.4 * u(v0 + creep * lap.get_value()),
            buff=0, color=P.ORANGE, stroke_width=4, tip_length=0.16))
        trail = VGroup()
        for j in range(4):
            trail.add(_mapped_orbit(a_s, e_s, v0 + creep * j, k, C, P.GREEN, 1.2, 0.25))
        cap = layout.say(self, "Their extra pull makes a distant orbit's direction creep forward",
                         cap, hold=False)
        self.play(FadeOut(names), Transform(rings, small), FadeIn(zoom), Create(live), FadeIn(body),
                  GrowArrow(apse), run_time=1.4)
        for j in range(3):
            self.add(trail[j])
            self.play(lap.animate.set_value(j + 1), run_time=1.2, rate_func=rate_functions.linear)
        self.add(trail[3])

        sped = layout.label("(sped up enormously)", font_size=18, color=P.FG)
        facts = VGroup(
            layout.label(f"{sed['name']}, for scale", font_size=20, color=P.GREEN, weight="BOLD"),
            layout.label(f"one orbit: {int(round(d['sedna']['orbit_yr'], -2)):,} yr", font_size=18,
                         color=P.FG),
            layout.label(f"one full turn of its apse: {d['sedna']['precession_myr'] / 1000:.1f} Gyr",
                         font_size=18, color=P.ORANGE),
            layout.label(f"≈ {d['sedna']['orbits_per_turn']:,.0f} orbits per turn", font_size=18,
                         color=P.FG),
            sped,
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.22).move_to(np.array([3.6, 0.4, 0]))
        cap = layout.say(self, f"This is apsidal precession: slow, but the Solar System is "
                               f"{d['age_myr'] / 1000:.1f} Gyr old", cap, hold=False)
        self.play(LaggedStart(*[FadeIn(f, shift=LEFT * 0.1) for f in facts], lag_ratio=0.3),
                  lap.animate.set_value(3.6), run_time=1.8, rate_func=rate_functions.linear)
        self.play(lap.animate.set_value(5.0), run_time=timing.reading_time(cap, facts) - 0.5,
                  rate_func=rate_functions.linear)

        # ---- beat 2: precession period vs distance, real ETNOs ----------------
        a_log_max = np.ceil(2 * np.log10(max(o["a"] for o in d["objects"]))) / 2
        ax, ax_lbls = stage.plot_axes(
            [2.0, a_log_max, 0.5], [1.0, 4.0, 1.0], 7.2, 3.9, np.array([-0.9, 0.3, 0]),
            [(np.log10(v), f"{v:,}") for v in (100, 300, 1000, 3000) if np.log10(v) <= a_log_max],
            [(1, "10"), (2, "100"), (3, "1,000"), (4, "10,000")],
            "semi-major axis a (AU)", "one turn of the apse (Myr)")
        curve = widgets.curve(ax, np.log10(d["curve_a_au"]), np.log10(d["curve_period_myr"]),
                              color=P.ORANGE, stroke_width=3.5)
        c_lbl = layout.label(f"line: any orbit with perihelion {d['curve_q_au']:.0f} AU", font_size=18,
                             color=P.ORANGE)
        c_lbl.move_to(ax.c2p(a_log_max - 0.02, 1.35), aligned_edge=RIGHT)
        age = DashedLine(ax.c2p(2.0, np.log10(d["age_myr"])), ax.c2p(a_log_max, np.log10(d["age_myr"])),
                         color=P.MUTED, stroke_width=2)
        age_lbl = layout.label("age of the Solar System", font_size=18, color=P.FG)
        age_lbl.next_to(ax.c2p(2.02, np.log10(d["age_myr"])), UP, buff=0.08, aligned_edge=LEFT)
        pts = VGroup(*[Dot(ax.c2p(np.log10(o["a"]), np.log10(o["period_myr"])), radius=0.08,
                           color=P.GREEN) for o in d["objects"]])
        pts_lbl = layout.label(f"dots: {len(d['objects'])} reference orbits", font_size=18, color=P.GREEN)
        pts_lbl.move_to(ax.c2p(a_log_max - 0.02, 1.75), aligned_edge=RIGHT)
        rate = MathTex(r"\dot\varpi \;\propto\; \frac{1}{a^{7/2}\,(1-e^2)^2}", color=P.ORANGE).scale(0.8)
        rate.move_to(np.array([4.75, 0.9, 0]))
        cap = layout.say(self, "The turning rate falls steeply with distance a", cap, hold=False)
        self.play(*[FadeOut(m) for m in [live, body, apse, trail, rings, sun, zoom, facts]],
                  Create(ax), FadeIn(ax_lbls), run_time=1.0)
        self.play(Write(rate), Create(curve), FadeIn(c_lbl), Create(age), FadeIn(age_lbl), run_time=1.6)
        timing.hold_to_read(self, cap, settle=0.2)
        cap = layout.say(self, "One turn takes a few hundred Myr to Gyr; each orbit has its own rate",
                         cap, hold=False)
        self.play(LaggedStart(*[GrowFromCenter(p) for p in pts], lag_ratio=0.1), FadeIn(pts_lbl))
        timing.hold_to_read(self, cap, settle=0.3)

        # ---- beat 3: start them aligned, watch the alignment dissolve ---------
        C2 = np.array([-3.5, 0.0, 0.0])
        Rd = 2.0
        rates = np.deg2rad([o["rate_deg_per_myr"] for o in d["objects"]])
        v_start = np.deg2rad(60.0)
        clock = ValueTracker(0.0)
        ring = Circle(radius=Rd, color=P.MUTED, stroke_width=1).move_to(C2).set_stroke(opacity=0.5)
        sun2 = orbits.sun(radius=0.08).move_to(C2)
        arrows = always_redraw(lambda: VGroup(*[
            Arrow(C2, C2 + Rd * u(v_start + r * clock.get_value()), buff=0, color=P.GREEN,
                  stroke_width=3, tip_length=0.15) for r in rates]))
        t_lbl = always_redraw(lambda: layout.label(
            f"t = {clock.get_value():,.0f} Myr", font_size=22, color=P.FG).move_to(C2 + np.array([0, 2.6, 0])))
        tt_ = np.array(d["decohere_t_myr"])
        rb_ = np.array(d["decohere_r_bar"])
        ax2, lbl2 = stage.plot_axes(
            [0, 4500, 1500], [0, 1, 0.5], 5.4, 3.2, np.array([3.6, 0.55, 0]),
            [(v, f"{v:,}") for v in (0, 1500, 3000, 4500)],
            [(v, f"{v:.1f}") for v in (0, 0.5, 1.0)],
            "time (Myr)", "alignment R̄")
        trace = always_redraw(lambda: widgets.curve(
            ax2, np.append(tt_[tt_ <= clock.get_value()], clock.get_value()),
            np.append(rb_[tt_ <= clock.get_value()], np.interp(clock.get_value(), tt_, rb_)),
            color=P.GREEN, stroke_width=3))
        cap = layout.say(self, "Start the ten real orbits aligned and let each turn at its own rate",
                         cap, hold=False)
        self.play(*[FadeOut(m) for m in [ax, ax_lbls, curve, c_lbl, age, age_lbl, pts, pts_lbl, rate]],
                  run_time=0.35)
        self.play(FadeIn(sun2), Create(ring), FadeIn(arrows), FadeIn(t_lbl), Create(ax2), FadeIn(lbl2),
                  run_time=0.8)
        self.add(trace)
        self.play(clock.animate.set_value(d["t_half_myr"]), run_time=3.5, rate_func=rate_functions.linear)
        half = DashedLine(ax2.c2p(d["t_half_myr"], 0), ax2.c2p(d["t_half_myr"], 1), color=P.ORANGE,
                          stroke_width=2)
        half_lbl = layout.label(f"R̄ below 0.5 after {d['t_half_myr']:.0f} Myr", font_size=18,
                                color=P.ORANGE)
        half_lbl.next_to(ax2.c2p(d["t_half_myr"], 1.0), RIGHT, buff=0.12)
        self.play(Create(half), FadeIn(half_lbl))
        obs = DashedLine(ax2.c2p(0, d["r_bar_observed"]), ax2.c2p(4500, d["r_bar_observed"]),
                         color=P.GREEN, stroke_width=1.5).set_stroke(opacity=0.7)
        obs_lbl = layout.label(f"reference sky: {d['r_bar_observed']:.2f}", font_size=18, color=P.GREEN)
        obs_lbl.next_to(ax2.c2p(4500, d["r_bar_observed"]), UP, buff=0.08, aligned_edge=RIGHT)
        cap = layout.say(self, f"Over {d['age_myr'] / 1000:.1f} Gyr, today's alignment recurs only "
                               f"{100 * d['frac_time_above_observed']:.1f}% of the time", cap, hold=False)
        self.play(Create(obs), FadeIn(obs_lbl), run_time=0.6)
        self.play(clock.animate.set_value(d["age_myr"]), run_time=4.5, rate_func=rate_functions.linear)
        stage.unsay(self, cap)
        layout.show_takeaway(
            self, "Left alone, precession scrambles any alignment: something must hold it in place.",
            settle=1.5)


class P07Resonance(Scene):
    """Learning goal: when two orbital periods form a simple ratio, the bodies
    meet at the same places over and over, so the tugs add up instead of
    cancelling; the same lock can protect an orbit (Neptune and Pluto)."""

    def construct(self):
        d = _data()["resonance"]
        self.add(layout.scene_title("PREFACE 07", "Resonance: tugs that add up"))

        # ---- beat 1: where do the conjunctions land? --------------------------
        C = np.array([-3.4, -0.05, 0.0])
        r_in = 1.2
        ratio = ValueTracker(1.618)
        clock = ValueTracker(0.0)  # in inner orbital periods

        def r_out():
            return r_in * ratio.get_value() ** (2 / 3)

        n_conj = ValueTracker(60)

        def conj_angles(t_max=None):
            n_max = int(n_conj.get_value())
            r = ratio.get_value()
            out = []
            for kk in range(1, n_max + 1):
                t_k = kk * r / (r - 1.0)
                if t_max is not None and t_k > t_max:
                    break
                out.append(2 * np.pi * kk / (r - 1.0))
            return out

        inner = always_redraw(lambda: Circle(radius=r_in, color=P.FG, stroke_width=1.6)
                              .move_to(C).set_stroke(opacity=0.7))
        outer = always_redraw(lambda: Circle(radius=r_out(), color=P.GREEN, stroke_width=1.6)
                              .move_to(C).set_stroke(opacity=0.7))
        sun = orbits.sun(radius=0.08).move_to(C)
        p_in = always_redraw(lambda: Dot(C + r_in * u(2 * np.pi * clock.get_value()), radius=0.09,
                                         color=P.FG))
        p_out = always_redraw(lambda: Dot(C + r_out() * u(2 * np.pi * clock.get_value()
                                                        / ratio.get_value()),
                                          radius=0.09, color=P.GREEN))
        kicks = always_redraw(lambda: VGroup(*[
            Line(C + (r_out() + 0.08) * u(th), C + (r_out() + 0.42) * u(th), color=P.ORANGE,
                 stroke_width=4)
            for th in conj_angles(clock.get_value())]))
        lbl_in = layout.label("planet", font_size=18, color=P.FG).move_to(C + np.array([0, -0.4, 0]))
        lbl_out = layout.label("small body (green orbit)", font_size=18, color=P.GREEN)
        lbl_out.move_to(np.array([C[0], -2.4, 0]))

        # net push: kicks head to tail (as in Preface 05); the chain is drawn
        # the same total length however many kicks there are.
        mid = np.array([3.9, -1.0, 0.0])
        L_total = 2.6

        def net_chain():
            angs = conj_angles(clock.get_value())
            if not angs:
                return VGroup()
            ch, _, _ = _chain(angs, L_total / max(10, len(angs)), ORIGIN, P.ORANGE, 2.5,
                              center=mid)
            return ch

        net = always_redraw(net_chain)

        def net_text():
            angs = conj_angles(clock.get_value())
            tot = float(np.hypot(np.sum(np.cos(angs)), np.sum(np.sin(angs)))) if angs else 0.0
            if not angs:
                txt = "no kicks yet"
            elif len(angs) == 1:
                txt = "1 kick so far"
            else:
                txt = f"{len(angs)} kicks add up to {tot:.1f} kicks"
            return layout.label(txt, font_size=20, color=P.ORANGE).move_to(np.array([3.9, 0.65, 0]))

        net_lbl = always_redraw(net_text)
        net_head = layout.label("the kicks, laid head to tail", font_size=18, color=P.ORANGE)
        net_head.move_to(np.array([3.9, 1.1, 0]))
        rat_lbl = always_redraw(lambda: VGroup(
            MathTex(r"P_{\rm body} / P_{\rm planet} =", color=P.FG).scale(0.7),
            DecimalNumber(ratio.get_value(), num_decimal_places=3, color=P.FG).scale(0.7),
        ).arrange(RIGHT, buff=0.15).move_to(C + np.array([0, 2.75, 0])))

        self.play(FadeIn(sun), Create(inner), Create(outer), FadeIn(p_in), FadeIn(p_out),
                  FadeIn(lbl_in), FadeIn(lbl_out), FadeIn(rat_lbl), FadeIn(net_head))
        self.add(kicks, net, net_lbl)
        t_meet = 1.618 / 0.618
        cap = layout.say(self, "Each time the two line up, the planet tugs the body (orange tick)",
                         hold=False)
        self.play(clock.animate.set_value(4 * t_meet + 0.3), run_time=3.0,
                  rate_func=rate_functions.linear)
        cap = layout.say(self, "No simple ratio: the meetings drift around and the kicks cancel", cap,
                         hold=False)
        self.play(clock.animate.set_value(10 * t_meet + 0.3), run_time=3.5,
                  rate_func=rate_functions.linear)

        cap = layout.say(self, "At exactly 3 : 2, every meeting lands in one place: kicks pile up",
                         cap, hold=False)
        self.play(clock.animate.set_value(0.0), ratio.animate.set_value(1.5), run_time=0.8)
        self.play(clock.animate.set_value(10 * 3 + 0.3), run_time=5.0, rate_func=rate_functions.linear)

        # ---- beat 2: turn the knob --------------------------------------------
        n_knob = 24
        cap = layout.say(self, f"Turn the knob: {n_knob} meetings pile up only very near 3 : 2", cap,
                         hold=False)
        self.play(FadeOut(p_in), FadeOut(p_out), run_time=0.4)
        self.remove(p_in, p_out)
        n_conj.set_value(n_knob)
        clock.set_value(200.0)
        self.play(ratio.animate.set_value(1.46), run_time=1.0, rate_func=rate_functions.smooth)
        self.play(ratio.animate.set_value(1.54), run_time=4.0, rate_func=rate_functions.linear)
        self.play(ratio.animate.set_value(1.5), run_time=1.0, rate_func=rate_functions.smooth)

        # ---- beat 3: Neptune and Pluto in Neptune's turning frame -------------
        pr = d["protected"]
        un = d["unprotected"]
        Cn = np.array([-3.0, -0.2, 0.0])
        sc = 2.3 / d["pluto"]["Q"]
        nep_orbit = DashedVMobject(Circle(radius=sc * d["neptune"]["a"], color=P.FG, stroke_width=1.5)
                                   .move_to(Cn), num_dashes=60).set_stroke(opacity=0.6)
        sun3 = orbits.sun(radius=0.08).move_to(Cn)
        nep = Dot(Cn + sc * d["neptune"]["a"] * RIGHT, radius=0.11, color=P.FG)
        nep_lbl = layout.label("Neptune", font_size=18, color=P.FG).next_to(nep, DOWN, buff=0.3)
        frame_lbl = layout.label("view turning with Neptune", font_size=18, color=P.FG)
        frame_lbl.move_to(Cn + np.array([0, 2.85, 0]))

        def path(xs, ys, color, width=2.6):
            m = VMobject(color=color, stroke_width=width)
            m.set_points_as_corners([Cn + sc * np.array([x, y, 0]) for x, y in zip(xs, ys)])
            return m

        pl_path = path(pr["x"], pr["y"], P.GREEN)
        idx = ValueTracker(0)
        npt = len(pr["x"])
        pl_dot = always_redraw(lambda: Dot(
            Cn + sc * np.array([pr["x"][int(idx.get_value()) % npt], pr["y"][int(idx.get_value()) % npt], 0]),
            radius=0.08, color=P.GREEN))
        facts = VGroup(
            layout.label("Pluto", font_size=20, color=P.GREEN, weight="BOLD"),
            layout.label(f"perihelion {d['pluto']['q']:.1f} AU: inside Neptune's "
                         f"{d['neptune']['a']:.1f} AU orbit", font_size=18, color=P.FG),
            layout.label(f"periods {d['pluto']['period_yr']:.0f} yr / {d['neptune']['period_yr']:.0f} yr"
                         f" = {d['period_ratio']:.3f}  ≈ 3 : 2", font_size=18, color=P.FG),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.2).move_to(np.array([3.55, 1.9, 0]))
        cap = layout.say(self, "A real case: Neptune and Pluto, seen from a view turning with Neptune",
                         cap, hold=False)
        self.play(*[FadeOut(m) for m in [inner, outer, kicks, sun, lbl_in, lbl_out, rat_lbl, net,
                                         net_head, net_lbl]], run_time=0.4)
        self.remove(kicks, inner, outer, rat_lbl, net, net_lbl)
        self.play(FadeIn(sun3), Create(nep_orbit), FadeIn(nep), FadeIn(nep_lbl), FadeIn(frame_lbl),
                  LaggedStart(*[FadeIn(f) for f in facts], lag_ratio=0.3), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0.0)
        cycle = 3 * d["neptune"]["period_yr"]
        cap = layout.say(self, f"Over one 3 : 2 cycle ({cycle:.0f} yr) Pluto traces this loop", cap,
                         hold=False)
        self.add(pl_dot)
        self.play(Create(pl_path), idx.animate.set_value(npt - 1), run_time=4.0,
                  rate_func=rate_functions.linear)
        near = layout.label(f"closest to Neptune: {pr['min_dist_au']:.0f} AU", font_size=18,
                            color=P.GREEN)
        near2 = layout.label(f"at each meeting Pluto is out near {pr['r_at_conjunction_au']:.0f} AU",
                             font_size=18, color=P.FG)
        VGroup(near, near2).arrange(DOWN, aligned_edge=LEFT, buff=0.18).move_to(np.array([3.55, 0.1, 0]))
        cap = layout.say(self, "It crosses Neptune's orbit, yet the lock keeps every meeting far away",
                         cap, hold=False)
        self.play(FadeIn(near), FadeIn(near2), idx.animate.set_value(npt + npt // 3), run_time=1.5,
                  rate_func=rate_functions.linear)
        self.play(idx.animate.set_value(2 * npt - 1), run_time=timing.reading_time(cap, near),
                  rate_func=rate_functions.linear)

        bad = path(un["x"], un["y"], P.RED, 2.0)
        graze = Circle(radius=0.22, color=P.RED, stroke_width=2.5).move_to(nep)
        bad_lbl = VGroup(
            layout.label("red: same orbit, but meeting Neptune", font_size=18, color=P.RED),
            layout.label(f"at perihelion: it passes {un['min_dist_au']:.1f} AU away", font_size=18,
                         color=P.RED),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.1).move_to(np.array([3.55, -1.45, 0]))
        cap = layout.say(self, "Shift Pluto half a cycle and it would graze Neptune", cap, hold=False)
        self.play(FadeOut(pl_dot), pl_path.animate.set_stroke(opacity=0.35), Create(bad), FadeIn(bad_lbl),
                  LaggedStart(Create(graze), lag_ratio=0.0), run_time=2.0)
        timing.hold_to_read(self, cap, bad_lbl, settle=0.0)
        cap = layout.say(self, "Planet9's resonances can shelter distant bodies the same way", cap,
                         hold=False)
        self.play(FadeOut(graze), FadeOut(bad), FadeOut(bad_lbl), pl_path.animate.set_stroke(opacity=1),
                  run_time=0.6)
        idx.set_value(0)
        self.add(pl_dot)
        self.play(idx.animate.set_value(npt - 1), run_time=2.0, rate_func=rate_functions.linear)
        stage.unsay(self, cap)
        layout.show_takeaway(
            self, "Simple period ratios make tugs repeat: they can pump an orbit, or protect it.",
            settle=0.6)
