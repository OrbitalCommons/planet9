"""Batygin & Brown (2016) -- generation of highly inclined TNOs by Planet Nine.

The same Planet Nine that clusters the distant orbits also tips scattered-disk
objects out of the plane of the planets, some past 90 degrees onto retrograde
orbits; Neptune then pulls them inward, making objects like Drac and Niku. The
scene follows one test orbit as the planet tilts it, then shows the whole
reduced-scale run: the inclination distribution before and after, and where the
tilted orbits sit against the real high-inclination objects. Reproduced in
p9-2016-inclined-tnos; every series is the crate's own run
(anim.json -> papers -> p9-2016-inclined-tnos).
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Arrow,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    LaggedStart,
    Line,
    Polygon,
    Scene,
    ValueTracker,
    VGroup,
    VMobject,
    always_redraw,
    rate_functions,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, widgets

CRATE = "p9-2016-inclined-tnos"

DIAL_AT = np.array([4.1, 0.55, 0.0])
DIAL_W = 3.0


def tilted_orbit(i_deg):
    """An orbit seen edge-on, tipped by ``i_deg`` from the planets' plane, with
    its spin axis (orbital angular momentum): up for prograde, below the
    plane once the orbit runs backwards."""
    orbit = Line(DIAL_AT + LEFT * DIAL_W / 2, DIAL_AT + RIGHT * DIAL_W / 2,
                 color=P.ORANGE, stroke_width=3.2)
    spin = Arrow(DIAL_AT, DIAL_AT + UP * 1.35, buff=0, color=P.ORANGE, stroke_width=5,
                 max_tip_length_to_length_ratio=0.2)
    g = VGroup(orbit, spin)
    g.rotate(np.radians(i_deg), about_point=DIAL_AT)
    return g


def log_axes(x_lo, x_hi, y_hi, x_length, y_length):
    """Axes with log10(a) along x; returns (axes, tick labels)."""
    ax = widgets.axes([np.log10(x_lo), np.log10(x_hi), 1], [0, y_hi, 30],
                      x_length=x_length, y_length=y_length, shift_down=0)
    ticks = VGroup()
    for a in (30, 100, 300):
        ticks.add(layout.label(f"{a}", font_size=16, color=P.FG)
                  .next_to(ax.c2p(np.log10(a), 0), DOWN, buff=0.12))
        ticks.add(Line(ax.c2p(np.log10(a), 0), ax.c2p(np.log10(a), 0) + UP * 0.08,
                       color=P.MUTED, stroke_width=1.5))
    for i in range(30, int(y_hi) + 1, 30):
        ticks.add(layout.label(f"{i}°", font_size=16, color=P.FG)
                  .next_to(ax.c2p(np.log10(x_lo), i), LEFT, buff=0.12))
    return ax, ticks


class InclinedTnos2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        t_end = d["t_myr"]
        track = d["tracks"][0]
        high = d["high_i_deg"]

        self.add(paper.scene_header(CRATE))

        # 1. one test orbit, tipped by the planet
        ax, labels = widgets.labeled_axes(
            [0, t_end, 10], [0, 120, 30], x_label="time (Myr)",
            numbers=True, x_length=6.4, y_length=4.2, shift_down=-0.25, font_size=20)
        labels.add(layout.label("inclination (deg)", font_size=17, color=P.FG)
                   .rotate(np.pi / 2).next_to(ax, LEFT, buff=0.15))
        VGroup(ax, labels).shift(LEFT * 2.9)
        perp = DashedLine(ax.c2p(0, 90), ax.c2p(t_end, 90), color=P.MUTED, stroke_width=1.6)
        perp_lab = layout.label("90°: perpendicular to the planets", font_size=16,
                                color=P.FG).next_to(ax.c2p(0, 90), UP + RIGHT, buff=0.1)

        plane = Line(DIAL_AT + LEFT * (DIAL_W / 2 + 0.4), DIAL_AT + RIGHT * (DIAL_W / 2 + 0.4),
                     color=P.FG, stroke_width=2.2).set_opacity(0.7)
        plane_arrow = Arrow(DIAL_AT, DIAL_AT + UP * 1.35, buff=0, color=P.FG,
                            stroke_width=3, max_tip_length_to_length_ratio=0.2).set_opacity(0.7)
        plane_lab = VGroup(
            layout.label("seen edge-on", font_size=17, color=P.FG, weight="BOLD"),
            layout.label("white: the planets' plane and its axis", font_size=16, color=P.FG),
            layout.label("orange: the test orbit and its axis", font_size=16,
                         color=P.ORANGE),
            layout.label(f"starts at {track['a0_au']:.0f} AU; Planet Nine at "
                         f"{d['planet']['a_au']:.0f} AU", font_size=16, color=P.FG),
        ).arrange(DOWN, buff=0.09, aligned_edge=LEFT)
        plane_lab.next_to(DIAL_AT + DOWN * 1.75, DOWN, buff=0)
        sun = orbits.sun(radius=0.07).move_to(DIAL_AT)

        clock = ValueTracker(0.0)
        ts = np.array(track["t_myr"])
        incl = np.array(track["i_deg"])

        def i_now():
            return float(np.interp(clock.get_value(), ts, incl))

        def grow():
            t = clock.get_value()
            pts = [ax.c2p(x, y) for x, y in zip(ts, incl) if x <= t]
            pts.append(ax.c2p(t, i_now()))
            m = VMobject(color=P.ORANGE, stroke_width=3)
            m.set_points_as_corners(pts if len(pts) > 1 else pts * 2)
            return m

        curve = always_redraw(grow)
        head = always_redraw(lambda: Dot(ax.c2p(clock.get_value(), i_now()), radius=0.07,
                                         color=P.ORANGE))
        dial = always_redraw(lambda: tilted_orbit(i_now()))
        readout = always_redraw(lambda: layout.label(
            f"t = {clock.get_value():4.1f} Myr    i = {i_now():5.1f}°", font_size=18,
            color=P.ORANGE).move_to(DIAL_AT + np.array([0, 2.05, 0])))
        self.play(Create(ax), FadeIn(labels), Create(perp), FadeIn(perp_lab),
                  FadeIn(plane), FadeIn(plane_arrow), FadeIn(plane_lab), FadeIn(sun))
        self.add(curve, head, dial, readout)
        cap = layout.say(self, "One test orbit, slowly tipped over by Planet Nine's pull.",
                         hold=False)
        # run to the moment the orbit stands perpendicular, then on past it
        t_flip = float(ts[np.nonzero(incl >= 90.0)[0][0]])
        self.play(clock.animate.set_value(t_flip), run_time=7.0 * t_flip / t_end,
                  rate_func=rate_functions.linear)
        cap = layout.say(self, "Past 90° it circles the Sun backwards.", cap, hold=False)
        self.play(clock.animate.set_value(t_end), run_time=2.6, rate_func=rate_functions.linear)
        self.wait(1.0)
        for m in (curve, head, dial, readout):
            m.clear_updaters()
        self.play(FadeOut(VGroup(ax, labels, perp, perp_lab, plane, plane_arrow, plane_lab,
                                 sun, curve, head, dial, readout)), run_time=0.5)

        # 2. the whole run: inclinations before and after
        h = d["histogram"]
        centres = np.array(h["i_deg"])
        width = centres[1] - centres[0]
        edges = np.append(centres - width / 2, centres[-1] + width / 2)
        top = max(max(h["start"]), max(h["end"])) + 2
        start_max = edges[np.nonzero(h["start"])[0][-1] + 1]
        ax2, labels2 = widgets.labeled_axes(
            [0, 120, 30], [0, top, 5], x_label="inclination (deg)",
            numbers=True, x_length=9.0, y_length=3.9, shift_down=-0.25, font_size=20)
        labels2.add(layout.label("test orbits", font_size=17, color=P.FG)
                    .rotate(np.pi / 2).next_to(ax2, LEFT, buff=0.15))
        start = widgets.histogram(ax2, edges[:13], h["start"][:12], color=P.FG, opacity=0.3)
        end = widgets.histogram(ax2, edges[:13], h["end"][:12], color=P.ORANGE, opacity=0.65)
        mark = widgets.marker_line(ax2, high, (0, top), f"{high:.0f}°", color=P.FG,
                                   font_size=16, side=UP)
        key = VGroup(
            layout.label("at the start", font_size=17, color=P.FG),
            layout.label(f"after {t_end:.0f} Myr", font_size=17, color=P.ORANGE),
        ).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
        key.move_to(ax2.c2p(92, 0.82 * top))
        self.play(Create(ax2), FadeIn(labels2), run_time=0.8)
        cap = layout.say(
            self, f"{d['n_particles']} test orbits, all starting within {start_max:.0f}° "
            "of the planets' plane.", cap, hold=False)
        self.play(FadeIn(start, shift=UP * 0.3, lag_ratio=0.4), FadeIn(key[0]), run_time=2.2)
        self.wait(1.2)
        cap = layout.say(
            self, f"After {t_end:.0f} Myr, {d['n_high']} are tipped past {high:.0f}° "
            f"and {d['n_retrograde']} runs backwards.", cap, hold=False)
        self.play(FadeIn(end, lag_ratio=0.15), FadeIn(key[1]), start.animate.set_opacity(0.12),
                  run_time=1.8)
        tally = paper.result_readout(
            f"tipped past {high:.0f}°", f"{d['n_high']} of {d['n_particles']}",
            color=P.ORANGE).scale(0.8)
        tally[1][0].set_color(P.FG)
        tally.move_to(ax2.c2p(92, 0.45 * top))
        self.play(Create(mark), FadeIn(tally), run_time=0.9)
        self.wait(1.6)
        self.play(FadeOut(VGroup(ax2, labels2, start, end, mark, key, tally)), run_time=0.5)

        # 3. where they sit against the real steep objects
        ax3, ticks3 = log_axes(20, 700, 150, x_length=9.0, y_length=4.0)
        VGroup(ax3, ticks3).shift(np.array([-0.2, 0.35, 0]) - ax3.get_center())
        xl = layout.label("semi-major axis (AU, log scale)", font_size=17, color=P.FG)
        xl.next_to(ax3, DOWN, buff=0.45)
        yl = layout.label("inclination", font_size=17, color=P.FG).rotate(np.pi / 2)
        yl.next_to(ax3, LEFT, buff=0.7)

        start_dots = VGroup(*[
            Dot(ax3.c2p(np.log10(c["a0_au"]), c["i0_deg"]), radius=0.05, color=P.FG)
            .set_opacity(0.55) for c in d["cloud"]])
        self.play(Create(ax3), FadeIn(ticks3), FadeIn(xl), FadeIn(yl), FadeIn(start_dots),
                  FadeOut(cap), run_time=0.9)
        cap = layout.say(self, "Each test orbit climbs from its start to its steepest tilt.",
                         hold=False)
        climb = []
        for dot, c in zip(start_dots, d["cloud"]):
            tipped = c["i_peak_deg"] > high
            climb.append(dot.animate.move_to(
                ax3.c2p(np.log10(c["a_peak_au"]), c["i_peak_deg"]))
                .set_color(P.ORANGE if tipped else P.FG).set_opacity(1.0 if tipped else 0.55))
        self.play(*climb, run_time=2.8)
        self.wait(0.8)

        # the real steep objects, boxed; a label goes left where a neighbour sits to its right
        spots = [ax3.c2p(np.log10(o["a_au"]), o["i_deg"]) for o in d["known"]]
        known = VGroup()
        for o, p in zip(d["known"], spots):
            crowded = any(0 < q[0] - p[0] < 1.4 and abs(q[1] - p[1]) < 0.32 for q in spots)
            known.add(VGroup(Dot(p, radius=0.07, color=P.GREEN),
                             layout.label(o["name"], font_size=16, color=P.GREEN)
                             .next_to(p, LEFT if crowded else RIGHT, buff=0.1)))
        z_lo = ax3.c2p(np.log10(20), min(o["i_deg"] for o in d["known"]) - 12)
        z_hi = [known.get_right()[0] + 0.15, ax3.c2p(0, 150)[1], 0]
        zone = Polygon(z_lo, [z_hi[0], z_lo[1], 0], z_hi, [z_lo[0], z_hi[1], 0],
                       stroke_width=1.2, color=P.GREEN).set_fill(P.GREEN, opacity=0.07)
        zone_lab = layout.label("real steep objects", font_size=16, color=P.GREEN)
        zone_lab.next_to(zone, DOWN, buff=0.1)
        cap = layout.say(
            self, "The real steep objects orbit much closer in. "
            + ("None of ours got there." if d["n_delivered"] == 0
               else f"{d['n_delivered']} of ours got there."), cap, hold=False)
        self.play(FadeIn(zone), FadeIn(zone_lab),
                  LaggedStart(*[FadeIn(k, scale=1.4) for k in known], lag_ratio=0.5),
                  run_time=2.8)
        self.wait(1.2)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Planet Nine tips distant orbits steep and even retrograde.", settle=1.0)
