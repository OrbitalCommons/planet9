"""Batygin & Morbidelli (2017) -- Dynamical evolution induced by Planet Nine.

Orbit-averaged (secular) theory puts the anti-aligned objects on an island of
apsidal libration -- but every orbit on that island crosses Planet Nine's path,
so pure secular theory predicts the whole cluster should be cleared out. The
paper resolves this with mean-motion resonances: an object locked in, say, the
3:1 resonance only crosses Planet Nine's orbit when the planet is far away.
Resonances take over wherever the objects' aphelia reach Planet Nine's
perihelion, beyond a period ratio P/P9 ~ 0.1.

The portrait is Planet Nine's exactly ring-averaged potential plus the giant
planets' J2 field; the orbit-crossing mask, the resonance chain and the
critical period ratio are computed in p9-2017-dynamics
(anim.json -> papers -> p9-2017-dynamics).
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
    Line,
    Rectangle,
    Scene,
    ValueTracker,
    VGroup,
    VMobject,
    always_redraw,
    rate_functions,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, widgets

CRATE = "p9-2017-dynamics"

X0 = -90.0  # left edge of the Δϖ axis: both islands appear whole


def _wrap(dv):
    """Δϖ in degrees, wrapped into [X0, X0 + 360)."""
    return (np.asarray(dv) - X0) % 360.0 + X0


def _contour_segments(xs, ys, z, level):
    """Marching squares: line segments of z(y, x) = level in data coordinates."""
    segs = []
    for i in range(len(ys) - 1):
        for j in range(len(xs) - 1):
            c = [(xs[j], ys[i], z[i, j]), (xs[j + 1], ys[i], z[i, j + 1]),
                 (xs[j + 1], ys[i + 1], z[i + 1, j + 1]), (xs[j], ys[i + 1], z[i + 1, j])]
            pts = []
            for k in range(4):
                (x1, y1, z1), (x2, y2, z2) = c[k], c[(k + 1) % 4]
                if (z1 - level) * (z2 - level) < 0:
                    f = (level - z1) / (z2 - z1)
                    pts.append((x1 + f * (x2 - x1), y1 + f * (y2 - y1)))
            if len(pts) == 2:
                segs.append((pts[0], pts[1]))
            elif len(pts) == 4:
                segs.append((pts[0], pts[1]))
                segs.append((pts[2], pts[3]))
    return segs


def _chain(segs):
    """Join segments sharing endpoints into polylines."""
    key = lambda p: (round(p[0], 6), round(p[1], 6))  # noqa: E731
    ends = {}
    for n, (a, b) in enumerate(segs):
        ends.setdefault(key(a), []).append(n)
        ends.setdefault(key(b), []).append(n)
    used = [False] * len(segs)
    lines = []
    for n in range(len(segs)):
        if used[n]:
            continue
        used[n] = True
        line = [segs[n][0], segs[n][1]]
        for forward in (True, False):
            while True:
                tip = line[-1] if forward else line[0]
                nxt = [m for m in ends.get(key(tip), []) if not used[m]]
                if not nxt:
                    break
                m = nxt[0]
                used[m] = True
                a, b = segs[m]
                p = b if key(a) == key(tip) else a
                if forward:
                    line.append(p)
                else:
                    line.insert(0, p)
        lines.append(line)
    return lines


def _polylines(ax, lines, color, width=1.6, opacity=0.8):
    vm = VMobject(stroke_color=color, stroke_width=width, stroke_opacity=opacity)
    for line in lines:
        pts = [ax.c2p(x, y) for x, y in line]
        vm.start_new_path(pts[0])
        vm.add_points_as_corners(pts[1:])
    return vm


class Dynamics2017(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        por = d["portrait"]
        a9, e9, q9 = d["a9"], d["e9"], d["q9"]

        self.add(paper.scene_header(CRATE))

        # ---- 1. the secular portrait and the orbit-crossing zone -------------
        e = np.asarray(por["e"])
        dv = _wrap(por["dvarpi_deg"])
        order = np.argsort(dv)
        xs = np.append(dv[order], dv[order][0] + 360.0)
        h = np.asarray(por["h"])[:, order]
        h = np.hstack([h, h[:, :1]])
        cross = np.asarray(por["crossing"])[:, order]

        ax, labels = widgets.labeled_axes(
            [X0, X0 + 360, 90], [0, 1.0, 0.2],
            x_label="angle between the orbit's long axis and Planet Nine's (deg)",
            numbers=True, x_length=9.4, y_length=4.0, shift_down=-0.35, font_size=20)
        labels.add(layout.label("eccentricity", font_size=17, color=P.FG)
                   .rotate(np.pi / 2).next_to(ax, LEFT, buff=0.15))
        self.play(Create(ax), FadeIn(labels), run_time=0.8)

        de = e[1] - e[0]
        zone = VGroup()
        for i, ev in enumerate(e):
            j = 0
            while j < len(cross[i]):
                if not cross[i][j]:
                    j += 1
                    continue
                k = j
                while k + 1 < len(cross[i]) and cross[i][k + 1]:
                    k += 1
                x_lo = xs[j] - 2.5
                x_hi = min(xs[k] + 2.5, X0 + 360)
                p0, p1 = ax.c2p(max(x_lo, X0), ev - de / 2), ax.c2p(x_hi, ev + de / 2)
                r = Rectangle(width=p1[0] - p0[0], height=p1[1] - p0[1], stroke_width=0)
                zone.add(r.set_fill(P.RED, opacity=0.16).move_to((p0 + p1) / 2))
                j = k + 1

        band = (e > 0.05) & (e < 0.93)
        lo, hi = np.percentile(h[band], 4), np.max(h[band])
        levels = np.linspace(lo, hi, 16)[1:-1]
        contours = VGroup(*[
            _polylines(ax, _chain(_contour_segments(xs, e, h, lv)), P.FG, width=1.4, opacity=0.55)
            for lv in levels])
        cap = layout.say(self, "Averaged over many laps, an orbit drifts along one of these curves.",
                         hold=False)
        self.play(Create(contours, lag_ratio=0.05), run_time=3.2)

        # the anti-aligned island: the maximum of H on the Δϖ = 180° column
        j180 = int(np.argmin(np.abs(xs - 180.0)))
        i_top = int(np.argmax(np.where(band, h[:, j180], -np.inf)))
        centre = (180.0, float(e[i_top]))
        lv = h[i_top, j180] - 0.28 * (h[i_top, j180] - levels[-4])
        loops = _chain(_contour_segments(xs, e, h, lv))
        loop = min(loops, key=lambda ln: np.hypot(np.mean([p[0] for p in ln]) - centre[0],
                                                   60 * (np.mean([p[1] for p in ln]) - centre[1])))
        path = [ax.c2p(x, y) for x, y in loop]
        seg = np.cumsum([0.0] + [np.linalg.norm(np.subtract(path[k + 1], path[k]))
                                 for k in range(len(path) - 1)])

        def along(s):
            s = (s % 1.0) * seg[-1]
            k = int(np.clip(np.searchsorted(seg, s) - 1, 0, len(path) - 2))
            f = (s - seg[k]) / max(seg[k + 1] - seg[k], 1e-9)
            return np.asarray(path[k]) + f * (np.asarray(path[k + 1]) - np.asarray(path[k]))

        t = ValueTracker(0.0)
        body = always_redraw(lambda: Dot(along(t.get_value()), radius=0.08, color=P.GREEN))
        tag = layout.label("opposite Planet Nine", font_size=17, color=P.GREEN)
        tag.next_to(ax.c2p(180, 1.0), UP, buff=0.15)
        tag_al = layout.label("lined up with Planet Nine", font_size=17, color=P.FG)
        tag_al.next_to(ax.c2p(0, 1.0), UP, buff=0.15)
        self.play(FadeIn(tag), FadeIn(tag_al), FadeIn(body), run_time=0.6)
        cap = layout.say(self, "Orbits opposite Planet Nine circle an island. That is the cluster.",
                         cap, hold=False)
        self.play(t.animate.set_value(1.0), run_time=3.6, rate_func=rate_functions.linear)

        key = layout.label("red: the orbit crosses Planet Nine's path", font_size=17, color=P.RED)
        key.next_to(ax.c2p(X0, 1.0), UP, buff=0.15).align_to(ax, LEFT)
        cap = layout.say(self, "But every orbit on that island crosses Planet Nine's path.", cap,
                         hold=False)
        self.play(FadeIn(zone), FadeOut(tag_al), FadeIn(key), run_time=1.2)
        self.play(t.animate.set_value(2.0), run_time=3.2, rate_func=rate_functions.linear)
        self.remove(body)
        self.play(FadeOut(VGroup(ax, labels, zone, contours, tag, key)), run_time=0.5)

        # ---- 2. resonance: crossing orbits that never meet ------------------
        chain = d["chain"]
        res = next(c for c in chain if c["j"] == 3)
        s = 3.2 / a9
        sun_at = np.array([2.9, 0.1, 0.0])
        sun = orbits.sun(0.1).move_to(sun_at)
        p9_orbit = orbits.ellipse_orbit(a9 * s, e9, color=P.BLUE, varpi=0.0).shift(sun_at)
        kbo_orbit = orbits.ellipse_orbit(res["a"] * s, res["e"], color=P.GREEN, varpi=np.pi,
                                         stroke_width=2.4).shift(sun_at)
        nep = orbits.ellipse_orbit(dataio.body("Neptune")["a_au"] * s, 0.0, color=P.MUTED,
                                   stroke_width=1.2).shift(sun_at)
        l9 = VGroup(layout.label("Planet Nine", font_size=19, color=P.BLUE, weight="BOLD"),
                    layout.label(f"a = {a9:.0f} AU,  e = {e9:.1f}", font_size=17, color=P.BLUE)
                    ).arrange(DOWN, buff=0.08, aligned_edge=LEFT)
        lk = VGroup(layout.label(f"an orbit in {res['j']}:1 resonance", font_size=19,
                                 color=P.GREEN, weight="BOLD"),
                    layout.label(f"a = {res['a']:.0f} AU,  nearest point {d['q_peri']:.0f} AU",
                                 font_size=17, color=P.GREEN)
                    ).arrange(DOWN, buff=0.08, aligned_edge=LEFT)
        VGroup(l9, lk).arrange(DOWN, buff=0.4, aligned_edge=LEFT).to_edge(LEFT, buff=0.6).shift(UP * 1.2)
        self.play(Create(p9_orbit), FadeIn(sun), FadeIn(nep), FadeIn(l9), Create(kbo_orbit),
                  FadeIn(lk), run_time=1.2)

        tau = ValueTracker(0.0)

        def pos(a_au, ecc, varpi, mean):
            nu = orbits.nu_from_mean_anomaly(ecc, mean)
            return sun_at + orbits.orbit_point(a_au * s, ecc, nu, varpi)

        p9_dot = always_redraw(lambda: Dot(pos(a9, e9, 0.0, np.pi + 2 * np.pi * tau.get_value()),
                                           radius=0.11, color=P.BLUE))
        kbo_dot = always_redraw(lambda: Dot(
            pos(res["a"], res["e"], np.pi, 2 * res["j"] * np.pi * tau.get_value()),
            radius=0.07, color=P.GREEN))
        self.add(p9_dot, kbo_dot)
        cap = layout.say(
            self, f"A resonant orbit keeps step: {res['j']} laps to the planet's one. "
            "They never meet.", cap, hold=False)
        self.play(tau.animate.set_value(1.0), run_time=6.5, rate_func=rate_functions.linear)
        self.remove(p9_dot, kbo_dot)
        self.play(FadeOut(VGroup(p9_orbit, kbo_orbit, nep, sun, l9, lk)), run_time=0.5)

        # ---- 3. where resonances take over ---------------------------------
        crit = d["critical_ratio"]
        ax2, labels2 = widgets.labeled_axes(
            [0, 0.55, 0.1], [0, 900, 200],
            x_label="orbital period, as a fraction of Planet Nine's",
            numbers=True, x_length=8.0, y_length=4.1, shift_down=-0.4, font_size=20)
        labels2.add(layout.label("farthest point of the orbit (AU)", font_size=17, color=P.FG)
                    .rotate(np.pi / 2).next_to(ax2, LEFT, buff=0.15))
        ax2.shift(LEFT * 1.9)
        labels2.shift(LEFT * 1.9)
        self.play(Create(ax2), FadeIn(labels2), run_time=0.8)
        q9_line = DashedLine(ax2.c2p(0, q9), ax2.c2p(0.55, q9), color=P.BLUE, stroke_width=2)
        q9_lab = VGroup(layout.label("Planet Nine's", font_size=16, color=P.BLUE),
                        layout.label(f"nearest point, {q9:.0f} AU", font_size=16, color=P.BLUE)
                        ).arrange(DOWN, buff=0.06)
        q9_lab.next_to(q9_line.get_end(), RIGHT, buff=0.15)

        stems = VGroup()
        for c in chain:
            x = c["period_ratio"]
            if x > 0.55:
                continue
            col = P.ORANGE if c["reaches_p9"] else P.FG
            stems.add(VGroup(Line(ax2.c2p(x, 0), ax2.c2p(x, c["aphelion"]), color=col,
                                  stroke_width=3, stroke_opacity=0.8),
                             Dot(ax2.c2p(x, c["aphelion"]), radius=0.055, color=col)))
        names = VGroup(*[
            layout.label(f"{c['j']}:1", font_size=16, color=P.ORANGE)
            .next_to(ax2.c2p(c["period_ratio"], c["aphelion"]), UP, buff=0.1)
            for c in chain if c["j"] in (2, 3, 4, 5)])
        cap = layout.say(self, "Each stem is one resonance. Longer periods swing farther out.",
                         cap, hold=False)
        self.play(Create(stems, lag_ratio=0.15), run_time=2.6)
        self.play(FadeIn(names), Create(q9_line), FadeIn(q9_lab), run_time=1.0)
        self.wait(0.6)

        mark = DashedLine(ax2.c2p(crit, 0), ax2.c2p(crit, 900), color=P.ORANGE, stroke_width=2)
        legend = VGroup(
            layout.label("orange: reaches Planet Nine's path", font_size=16, color=P.ORANGE),
            layout.label("white: stays inside it", font_size=16, color=P.FG),
        ).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
        legend.next_to(ax2.c2p(crit + 0.02, 850), RIGHT, buff=0.0)
        readout = paper.result_readout("crossing starts at", f"{crit:.2f} of its period",
                                       color=P.ORANGE).scale(0.8)
        readout[1][0].set_color(P.FG)
        side = VGroup(readout)
        lower, upper = d["published_transition_period_ratio"]
        alt = d["alternative_planet"]
        side.add(layout.label(f"paper: {lower:.2f}–{upper:.2f} of its period",
                              font_size=16, color=P.FG))
        side.add(layout.label(
            f"alternate: a = {alt['a_au']:.0f} AU, e = {alt['e']:.1f}\n"
            f"computed transition: {d['critical_ratio_600']:.2f}",
            font_size=16, color=P.SUBTLE))
        side.arrange(DOWN, buff=0.2)
        side.next_to(ax2, RIGHT, buff=0.5).shift(UP * 0.9)
        cap = layout.say(
            self, f"Past {crit:.2f} of Planet Nine's period, every orbit reaches its path.",
            cap, hold=False)
        self.play(Create(mark), FadeIn(legend), run_time=1.0)
        self.play(FadeIn(side, shift=LEFT * 0.1), run_time=0.8)
        self.wait(2.2)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Orbits that cross Planet Nine's path survive only inside its resonances.",
            settle=1.0)
