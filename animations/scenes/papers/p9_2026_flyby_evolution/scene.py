"""Pfalzner, Wagner & Bischoff (2026) -- the flyby, 4.5 billion years on.

A 0.8 solar-mass star on a parabolic orbit passes 110 AU from the young Sun,
inclined 70 degrees to its disc. The scene flies the crate's exact perturber
trajectory past the crate's disc of tracers, then morphs each drawn tracer
from its circular pre-flyby orbit to the orbit the crate's integration left it
on, coloured by the Table 1 family it falls in. It then sets the computed
family census against Table 1, and follows the tracers left with perihelia near
Neptune through the crate's reduced-scale long-term integration. That run
covers 5 Myr, so the paper's 10 Myr and 4.5 Gyr losses are quoted, not drawn.
Data: anim.json -> papers -> p9-2026-flyby-evolution.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    Cross,
    Dot,
    FadeIn,
    FadeOut,
    Indicate,
    LaggedStart,
    Line,
    Polygon,
    Scene,
    Transform,
    ValueTracker,
    VGroup,
    VMobject,
    always_redraw,
    linear,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-flyby-evolution"

FAMILY = {
    "cold KB": ("Kuiper belt", P.GREEN),
    "hot KB": ("Kuiper belt", P.GREEN),
    "detached": ("detached and Sedna-like", P.TEAL),
    "Sedna-like": ("detached and Sedna-like", P.TEAL),
    "inclined": ("steeply tilted or backwards", P.PURPLE),
    "retrograde": ("steeply tilted or backwards", P.PURPLE),
    "inner": ("thrown in among the planets", P.RED),
    None: ("in none of the paper's families", P.MUTED),
}
BAR_COLOUR = {
    "cold KB": P.GREEN, "hot KB": P.GREEN, "detached": P.TEAL, "Sedna-like": P.TEAL,
    "inclined": P.PURPLE, "retrograde": P.PURPLE, "inner": P.RED,
}

# view of the disc frame: turned by AZ about the disc pole, tilted EL toward us
AZ, EL = np.radians(30.0), np.radians(28.0)
SCALE = 3.5 / 300.0  # scene units per AU
CENTRE = np.array([-2.0, 0.35, 0.0])
CLIP_AU = 280.0
# drawn post-flyby orbits are cut where they run beyond this distance
ORBIT_CLIP_AU = 230.0


def view(x, y, z):
    """Project disc-frame AU coordinates onto the screen."""
    xr = x * np.cos(AZ) - y * np.sin(AZ)
    yr = x * np.sin(AZ) + y * np.cos(AZ)
    return CENTRE + SCALE * np.array([xr, yr * np.sin(EL) + z * np.cos(EL), 0.0])


def polyline(points, color, stroke_width=1.6, opacity=0.8):
    m = VMobject(color=color, stroke_width=stroke_width)
    m.set_points_as_corners(points)
    return m.set_stroke(opacity=opacity)


def broken_polyline(points, color, stroke_width, opacity):
    """A polyline through ``points`` that breaks wherever a point is None.

    Returns None when no run of two or more points survives.
    """
    runs, run = [], []
    for p in points:
        if p is None:
            if len(run) > 1:
                runs.append(run)
            run = []
        else:
            run.append(p)
    if len(run) > 1:
        runs.append(run)
    if not runs:
        return None
    m = VMobject(color=color, stroke_width=stroke_width)
    for r in runs:
        m.start_new_path(r[0])
        m.add_points_as_corners(r[1:])
    return m.set_stroke(opacity=opacity)


def ring(r, n, color, stroke_width=1.4, opacity=0.6):
    t = np.linspace(0, 2 * np.pi, n)
    return polyline([view(r * np.cos(u), r * np.sin(u), 0.0) for u in t], color,
                    stroke_width, opacity)


def pct(x):
    return f"{100 * x:.1f}%" if x < 0.1 else f"{100 * x:.0f}%"


class FlybyEvolution2026(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        fb = d["flyby"]
        disc = d["disc"]

        self.add(paper.scene_header(CRATE))

        # 1. the encounter: the star's real path past the disc of tracers
        sun = orbits.sun(radius=0.07).move_to(view(0, 0, 0)).set_z_index(5)
        nep_au = dataio.body("Neptune")["a_au"]
        nep = ring(nep_au, 64, P.FG, stroke_width=1.6, opacity=0.9)
        nep_text = layout.label("Neptune's orbit", font_size=16, color=P.FG)
        nep_text.move_to(view(0, -disc["r_max_au"], 0) + DOWN * 0.5 + LEFT * 1.5)
        nep_lab = VGroup(nep_text, Line(nep_text.get_right() + RIGHT * 0.06,
                                        view(nep_au * 0.5, -nep_au * 0.87, 0), color=P.FG,
                                        stroke_width=1.0).set_stroke(opacity=0.7))
        edges = VGroup(ring(disc["r_min_au"], 72, P.MUTED, 1.0, 0.5),
                       ring(disc["r_max_au"], 96, P.MUTED, 1.0, 0.5))
        drawn = d["drawn_orbits"]
        before = VGroup(*[ring(o["r0_au"], len(o["x"]), P.GREEN, 1.2, 0.55) for o in drawn])
        disc_lab = layout.label(
            f"the young disk: {disc['r_min_au']:.0f}–{disc['r_max_au']:.0f} AU, circular orbits",
            font_size=16, color=P.GREEN)
        disc_lab.next_to(view(0, disc["r_max_au"], 0), UP, buff=0.3)

        path = fb["path"]
        pts = [view(p["x"], p["y"], p["z"]) for p in path
               if np.linalg.norm([p["x"], p["y"], p["z"]]) <= CLIP_AU]
        k = ValueTracker(0.0)
        star = always_redraw(lambda: Dot(pts[min(int(k.get_value()), len(pts) - 1)], radius=0.1,
                                         color=P.ORANGE).set_z_index(6))
        trail = always_redraw(lambda: polyline(pts[:max(2, int(k.get_value()) + 1)], P.ORANGE,
                                               stroke_width=2.0, opacity=0.9))
        peri = view(fb["periastron"]["x"], fb["periastron"]["y"], fb["periastron"]["z"])
        peri_dot = Dot(peri, radius=0.05, color=P.ORANGE)

        facts = VGroup(
            layout.label("the passing star", font_size=18, color=P.ORANGE, weight="BOLD"),
            layout.label(f"{fb['mass_solar']:.1f} solar masses", font_size=16),
            layout.label(f"closest approach {fb['q_au']:.0f} AU (dot)", font_size=16),
            layout.label(f"path tilted {fb['inclination_deg']:.0f}° to the disk", font_size=16),
            layout.label(f"{fb['periastron_speed_kms']:.1f} km/s at closest", font_size=16),
        ).arrange(DOWN, buff=0.15, aligned_edge=LEFT).move_to([4.2, 1.75, 0])

        self.play(FadeIn(sun), FadeIn(edges), Create(nep), run_time=0.6)
        cap = layout.say(self, "Before: a flat disk of small bodies around the young Sun",
                         hold=False)
        self.play(LaggedStart(*[Create(r) for r in before], lag_ratio=0.01), FadeIn(disc_lab),
                  FadeIn(nep_lab), run_time=1.6)
        self.wait(1.2)
        self.play(FadeOut(disc_lab), FadeIn(facts), run_time=0.4)
        cap = layout.say(self, "A star passes close by, on a path tilted steeply to the disk", cap,
                         hold=False)
        self.add(trail, star)
        i_peri = int(np.argmin([np.linalg.norm(p - peri) for p in pts]))
        self.play(k.animate.set_value(i_peri), run_time=3.0, rate_func=linear)
        self.play(FadeIn(peri_dot), FadeOut(nep_lab), run_time=0.4)

        # each orbit becomes the one the integration left it on; where that
        # orbit runs beyond the clip its line breaks instead of cutting a chord
        morphs, lost = [], []
        for b, o in zip(before, drawn):
            col = FAMILY[o["group"]][1]
            p3 = [view(x, y, z) if np.sqrt(x * x + y * y + z * z) <= ORBIT_CLIP_AU
                  else None for x, y, z in zip(o["x"], o["y"], o["z"])]
            a = broken_polyline(p3, col, 1.3, 0.75 if o["group"] else 0.4)
            if a is None:
                lost.append(FadeOut(b))
            else:
                morphs.append(Transform(b, a))
        cap = layout.say(self, "After: the orbits it leaves behind, coloured by family", cap,
                         hold=False)
        self.play(k.animate.set_value(len(pts) - 1), *morphs, *lost, run_time=3.5,
                  rate_func=linear)
        self.remove(star)
        seen = []
        key_rows = []
        for g in ("cold KB", "detached", "inclined", "inner", None):
            name, col = FAMILY[g]
            if name in seen:
                continue
            seen.append(name)
            key_rows.append(VGroup(
                Line(np.zeros(3), RIGHT * 0.35, color=col, stroke_width=3),
                layout.label(name, font_size=16, color=col if g else P.SUBTLE),
            ).arrange(RIGHT, buff=0.12))
        key = VGroup(*key_rows).arrange(DOWN, buff=0.15, aligned_edge=LEFT)
        key.next_to(facts, DOWN, buff=0.5, aligned_edge=LEFT)
        unb = VGroup(
            layout.label(f"{pct(d['unbound_fraction'])} of the disk is torn away entirely",
                         font_size=16, color=P.SUBTLE),
            layout.label(f"orbits are drawn out to {ORBIT_CLIP_AU:.0f} AU", font_size=16,
                         color=P.SUBTLE),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).next_to(key, DOWN, buff=0.3,
                                                               aligned_edge=LEFT)
        self.play(LaggedStart(*[FadeIn(r) for r in key_rows], lag_ratio=0.2), run_time=1.0)
        self.play(FadeIn(unb), run_time=0.4)
        self.wait(2.6)

        # 2. the family census against the paper's Table 1
        fams = d["families"]
        x_bar = -2.3
        per = 16.0  # scene units per unit fraction
        rows = VGroup()
        ticks = VGroup()
        for j, f in enumerate(fams):
            y = 2.25 - 0.66 * j
            col = BAR_COLOUR[f["label"]]
            lab = layout.label(f["label"], font_size=17, color=col).next_to([x_bar, y, 0], LEFT,
                                                                            buff=0.25)
            bar = Polygon([x_bar, y - 0.2, 0], [x_bar + per * f["fraction"], y - 0.2, 0],
                          [x_bar + per * f["fraction"], y + 0.2, 0], [x_bar, y + 0.2, 0],
                          stroke_width=0).set_fill(col, opacity=0.7)
            tick = Line([x_bar + per * f["published_t0"], y - 0.3, 0],
                        [x_bar + per * f["published_t0"], y + 0.3, 0], color=P.FG,
                        stroke_width=3)
            nums = VGroup(
                layout.label(pct(f["fraction"]), font_size=17, color=col),
                layout.label(pct(f["published_t0"]), font_size=17, color=P.FG),
            ).arrange(RIGHT, buff=0.5)
            nums.move_to([5.5, y, 0])
            rows.add(VGroup(lab, bar, nums))
            ticks.add(tick)
        heads = VGroup(layout.label("here", font_size=16, color=P.GREEN),
                       layout.label("paper", font_size=16, color=P.FG)).arrange(RIGHT, buff=0.5)
        heads.move_to([5.5, 2.85, 0])
        base = Line([x_bar, 2.65, 0], [x_bar, -2.0, 0], color=P.MUTED, stroke_width=1.2)
        tick_key = VGroup(Line(UP * 0.15, DOWN * 0.15, color=P.FG, stroke_width=3),
                          layout.label("white tick: the paper's share, just after the flyby",
                                       font_size=16, color=P.FG)).arrange(RIGHT, buff=0.15)
        tick_key.move_to([0.4, -2.35, 0])
        self.play(LaggedStart(
            FadeOut(VGroup(sun, edges, nep, before, trail, peri_dot, facts, key, unb)),
            FadeIn(VGroup(base, heads)), lag_ratio=0.5), run_time=1.0)
        cap = layout.say(
            self, f"Sort all {d['n_tracers']:,} simulated bodies into the paper's families", cap,
            hold=False)
        self.play(LaggedStart(*[FadeIn(r) for r in rows], lag_ratio=0.12), run_time=1.6)
        self.play(LaggedStart(*[Create(t) for t in ticks], lag_ratio=0.08), FadeIn(tick_key),
                  run_time=1.0)
        self.wait(1.2)
        steep = [j for j, f in enumerate(fams) if f["label"] in ("inclined", "retrograde")]
        cap = layout.say(self, "Tilted and backwards orbits come out rarer here than in the paper",
                         cap, hold=False)
        self.play(*[Indicate(rows[j], scale_factor=1.04, color=P.PURPLE) for j in steep],
                  run_time=1.4)
        self.wait(1.6)

        # 3. then the planets go to work on the tracers left near Neptune
        ev = d["evolution"]
        followed = ev["tracers"]
        q_lo, q_hi = d["near_neptune_band_au"]
        a_max = 150
        plot = Plot((0, a_max), (0, 45), [0, 50, 100, 150], [0, 10, 20, 30, 40],
                    "orbit size  (semi-major axis, AU)", "perihelion  (AU)",
                    width=5.2, height=3.5, centre=(-3.0, 0.5))
        band = plot.band(0, a_max, q_lo, q_hi, P.ORANGE, opacity=0.14)
        band_lab = layout.label(f"perihelion near Neptune: {q_lo:.0f}–{q_hi:.0f} AU",
                                font_size=16, color=P.ORANGE)
        band_lab.next_to(plot.p(a_max / 2, q_hi), UP, buff=0.1)
        movers = VGroup()
        for tr in followed:
            s = tr["start"]
            if s["a_au"] > a_max:
                continue
            dot = Dot(plot.p(s["a_au"], s["q_au"]), radius=0.045, color=P.GREEN)
            e = tr["unresolved_at"] or tr["end"]
            dot.unresolved = tr["status"] == "unresolved"
            dot.end = None if e is None else plot.p(min(e["a_au"], a_max), max(e["q_au"], 0))
            dot.left_band = not tr["still_near_neptune"]
            movers.add(dot)
        tt = np.array(ev["t_myr"])
        loss = np.array(ev["loss"])
        upper = np.array(ev["loss_upper"])
        bracket = f"{pct(d['near_neptune_loss'])}–{pct(d['near_neptune_loss_upper'])}"
        t_plot = Plot((0, ev["span_myr"]), (0, 0.2), list(range(int(ev["span_myr"]) + 1)),
                      [0, 0.05, 0.1, 0.15, 0.2], "million years after the flyby",
                      "loss from the band", width=4.2, height=3.5, centre=(4.1, 0.5),
                      y_fmt=lambda v: f"{100 * v:.0f}%")
        tk = ValueTracker(0.0)

        def traced():
            m = tt <= tk.get_value() + 1e-9
            if m.sum() < 2:
                return VGroup()
            curves = VGroup(t_plot.curve(tt[m], loss[m], P.ORANGE))
            if np.any(upper[m] > loss[m]):
                curves.add(t_plot.curve(tt[m], upper[m], P.PURPLE))
            return curves

        loss_curve = always_redraw(traced)
        bounds_key = layout.label("orange: excludes; purple: includes unresolved",
                                  font_size=16, color=P.SUBTLE)
        bounds_key.move_to([3.5, 2.65, 0])
        self.play(LaggedStart(
            FadeOut(VGroup(rows, ticks, heads, base, tick_key)),
            FadeIn(VGroup(plot, band, band_lab, movers, t_plot)), lag_ratio=0.5), run_time=1.0)
        cap = layout.say(
            self, f"Now follow {ev['n_followed']} bodies whose perihelion lies near Neptune", cap,
            hold=False)
        self.wait(1.6)
        self.add(loss_curve)
        if ev["unresolved_count"]:
            self.add(bounds_key)
        anims = []
        retired = VGroup()
        for dot in movers:
            if dot.end is not None:
                anims.append(dot.animate.move_to(dot.end).set_color(
                    P.PURPLE if dot.unresolved else P.ORANGE if dot.left_band else P.GREEN))
                if dot.unresolved:
                    retired.add(Cross(stroke_color=P.PURPLE, stroke_width=2)
                                .scale(0.07).move_to(dot.end))
            else:
                anims.append(FadeOut(dot))
        cap = layout.say(
            self, f"The loss bracket is {bracket} after "
            f"{ev['span_myr']:.0f} million years", cap, hold=False)
        self.play(*anims, tk.animate.set_value(tt[-1]), run_time=4.0, rate_func=linear)
        outcome_note = layout.label(
            f"{ev['unresolved_count']} unresolved; last accepted orbits marked ×"
            if ev["unresolved_count"] else f"{ev['unresolved_count']} unresolved encounters",
            font_size=16, color=P.SUBTLE)
        outcome_note.move_to([0, -2.4, 0])
        self.play(FadeIn(retired), FadeIn(outcome_note), run_time=0.6)
        cap = layout.say(
            self, "Only the upper loss bound counts unresolved paths as lost",
            cap, hold=False)
        self.play(Indicate(outcome_note, color=P.PURPLE), run_time=3.0)
        self.wait(1.5)
        pub_note = VGroup(
            layout.label(f"paper: {pct(ev['published_loss_10myr'])} by {d['published_early_epoch_myr']:g} Myr", font_size=16,
                         color=P.FG),
            layout.label(f"paper: {pct(ev['published_loss_4_5gyr'])} by {d['published_late_epoch_gyr']:g} Gyr", font_size=16,
                         color=P.FG),
        ).arrange(DOWN, buff=0.08, aligned_edge=LEFT)
        pub_note.next_to(t_plot.p(0, 0.2), DOWN + RIGHT, buff=0.15)
        cap = layout.say(
            self, f"The paper runs far longer and loses {pct(ev['published_loss_4_5gyr'])}", cap,
            hold=False)
        self.play(FadeIn(pub_note), run_time=0.6)
        self.wait(2.0)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"The band loses {bracket} in "
            f"{ev['span_myr']:.0f} Myr; paper: {pct(ev['published_loss_10myr'])} by {d['published_early_epoch_myr']:g} Myr.",
            settle=1.2)
