"""Khain, Batygin & Brown (2018) -- the distant Kuiper belt from a broad
primordial perihelion distribution.

At a = 345 AU (the paper's Figure 4) the secular paths of Planet Nine's
potential are drawn in the (Δϖ, q) plane, with the region where an orbit
crosses Planet Nine's shaded. Anti-aligned orbits live inside that region and
need resonances to survive; aligned orbits survive only on the high-perihelion
paths that never cross it. The crate's own N-body integration (Neptune, Planet
Nine and the J2-averaged giants) then evolves a narrow (q = 30-36 AU) and a
broad (q = 30-300 AU) primordial disk for the first 60 Myr of the paper's
4 Gyr, and the scene counts how many of each end aligned and non-crossing.
Data from p9-2018-kuiper-belt (anim.json -> papers -> p9-2018-kuiper-belt).
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    Cross,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    Rectangle,
    Scene,
    ValueTracker,
    VGroup,
    VMobject,
    always_redraw,
    rate_functions,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, widgets

CRATE = "p9-2018-kuiper-belt"

X0 = -90.0  # left edge of the Δϖ axis: both islands appear whole
Q_AXIS = 350.0  # top of the plotted perihelion axis
Q_CLIP = Q_AXIS - 5.0  # markers above the axis are pinned just under its top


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


def _contours(ax, xs, ys, z, level, color, width=1.4, opacity=0.55):
    vm = VMobject(stroke_color=color, stroke_width=width, stroke_opacity=opacity)
    for (x1, y1), (x2, y2) in _contour_segments(xs, ys, z, level):
        vm.start_new_path(ax.c2p(x1, y1))
        vm.add_line_to(ax.c2p(x2, y2))
    return vm


def _track_pos(p, t):
    """(Δϖ, q, a) of a particle at time t (Myr), interpolated between
    snapshots; Δϖ is unwrapped before interpolating."""
    ts = np.asarray(p["t_myr"])
    dv = np.degrees(np.unwrap(np.radians(p["dvarpi_deg"])))
    x = float(np.interp(t, ts, dv))
    return _wrap(x), float(np.interp(t, ts, p["q"])), float(np.interp(t, ts, p["a"]))


class KuiperBelt2018(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        por = d["portrait"]
        a_p = por["a"]
        a_lo, a_hi = d["a_window"]
        t_end = d["t_myr"]
        q_nep = dataio.body("Neptune")["a_au"]

        self.add(paper.scene_header(CRATE))

        # ---- 1. the phase plane in perihelion distance ----------------------
        e = np.asarray(por["e"])
        q = a_p * (1.0 - e)
        dv = _wrap(por["dvarpi_deg"])
        order = np.argsort(dv)
        xs = np.append(dv[order], dv[order][0] + 360.0)
        h = np.asarray(por["h"])[:, order]
        h = np.hstack([h, h[:, :1]])
        cross = np.asarray(por["crossing"])[:, order]
        rows = np.argsort(q)
        qs, h, cross = q[rows], h[rows], cross[rows]

        ax, labels = widgets.labeled_axes(
            [X0, X0 + 360, 90], [0, Q_AXIS, 50],
            x_label="angle between the orbit's long axis and Planet Nine's (deg)",
            numbers=True, x_length=8.0, y_length=4.0, shift_down=-0.3, font_size=22)
        labels.add(layout.label("closest approach to the Sun (AU)", font_size=17, color=P.FG)
                   .rotate(np.pi / 2).next_to(ax, LEFT, buff=0.15))
        VGroup(ax, labels).shift(LEFT * 1.7)
        nep = DashedLine(ax.c2p(X0, q_nep), ax.c2p(X0 + 360, q_nep), color=P.FG, stroke_width=2)
        nep_lab = layout.label("Neptune", font_size=16, color=P.FG)
        nep_lab.next_to(ax.c2p(X0 + 360, q_nep), RIGHT, buff=0.12)
        tag_al = layout.label("lined up with Planet Nine", font_size=16, color=P.FG)
        tag_al.next_to(ax.c2p(0, Q_AXIS), UP, buff=0.12)
        tag_anti = layout.label("opposite Planet Nine", font_size=16, color=P.FG)
        tag_anti.next_to(ax.c2p(180, Q_AXIS), UP, buff=0.12)
        self.play(Create(ax), FadeIn(labels), Create(nep), FadeIn(nep_lab), FadeIn(tag_al),
                  FadeIn(tag_anti), run_time=1.0)

        dq = qs[1] - qs[0]
        zone = VGroup()
        for i, qv in enumerate(qs):
            j = 0
            while j < len(cross[i]):
                if not cross[i][j]:
                    j += 1
                    continue
                k = j
                while k + 1 < len(cross[i]) and cross[i][k + 1]:
                    k += 1
                p0 = ax.c2p(max(xs[j] - 2.5, X0), max(qv - dq / 2, 0))
                p1 = ax.c2p(min(xs[k] + 2.5, X0 + 360), min(qv + dq / 2, Q_AXIS))
                r = Rectangle(width=p1[0] - p0[0], height=p1[1] - p0[1], stroke_width=0)
                zone.add(r.set_fill(P.RED, opacity=0.16).move_to((p0 + p1) / 2))
                j = k + 1

        band = (qs > 15) & (qs < 330)
        lo, hi = np.percentile(h[band], 4), np.max(h[band])
        levels = np.linspace(lo, hi, 16)[1:-1]
        contours = VGroup(*[_contours(ax, xs, qs, h, lv, P.FG) for lv in levels])
        cap = layout.say(self, f"An orbit {a_p:.0f} AU out drifts slowly along one of these curves.",
                         hold=False)
        self.play(Create(contours, lag_ratio=0.05), run_time=3.0)
        self.wait(0.6)

        key = VGroup(layout.label("red: the orbit crosses", font_size=17, color=P.RED),
                     layout.label("Planet Nine's path", font_size=17, color=P.RED)
                     ).arrange(DOWN, buff=0.08, aligned_edge=LEFT)
        key.next_to(ax, RIGHT, buff=0.45).align_to(ax, UP)
        cap = layout.say(self, "In the red, the orbit crosses Planet Nine's path. Most get thrown out.",
                         cap, hold=False)
        self.play(FadeIn(zone, lag_ratio=0.02), FadeIn(key), run_time=2.0)
        self.wait(1.4)

        # the aligned paths that never touch the red: all of them sit high up
        level, q_safe = d["aligned_safe_level"], d["aligned_safe_q_min"]
        near = np.abs(xs) < 90
        safe_levels = np.linspace(level, h[:, near].max(), 6)[:-1]
        safe_paths = VGroup()
        for lv in safe_levels:
            vm = VMobject(stroke_color=P.GREEN, stroke_width=2.4)
            for (x1, y1), (x2, y2) in _contour_segments(xs, qs, h, lv):
                if abs(x1) < 90 and abs(x2) < 90 and max(y1, y2) < 290:
                    vm.start_new_path(ax.c2p(x1, y1))
                    vm.add_line_to(ax.c2p(x2, y2))
            safe_paths.add(vm)
        floor = DashedLine(ax.c2p(X0, q_safe), ax.c2p(90, q_safe), color=P.GREEN, stroke_width=2)
        safe_read = paper.result_readout("the green loops stay beyond",
                                         f"{q_safe:.0f} AU", color=P.GREEN).scale(0.8)
        safe_read[1][0].set_color(P.FG)
        safe_read.next_to(key, DOWN, buff=0.45).align_to(key, LEFT)
        cap = layout.say(self, "Lined-up orbits are safe only on the green loops, far from the Sun.",
                         cap, hold=False)
        self.play(Create(safe_paths), run_time=1.6)
        self.play(Create(floor), FadeIn(safe_read), run_time=0.8)
        self.wait(1.8)
        self.play(FadeOut(safe_read), FadeOut(key), run_time=0.4)

        # ---- 2. the crate's N-body: narrow vs broad primordial disks -------
        clock = ValueTracker(0.0)

        def particle(p, color):
            ts = p["t_myr"]
            t_gone = ts[-1] if not p["survived"] else None

            def draw():
                t = clock.get_value()
                if t_gone is not None and t > t_gone:
                    x, y, _ = _track_pos(p, t_gone)
                    return Cross(scale_factor=0.09, stroke_color=P.RED, stroke_width=3).move_to(
                        ax.c2p(x, min(y, Q_CLIP)))
                x, y, a = _track_pos(p, t)
                off = not a_lo <= a <= a_hi or y > Q_CLIP
                dot = Dot(ax.c2p(x, min(y, Q_CLIP)), radius=0.065, color=color)
                return dot.set_opacity(0.3 if off else 1.0)

            return always_redraw(draw)

        def ends_safe(p):
            """Survived, lined up with Planet Nine, and above the green loops' floor."""
            x, y, _ = _track_pos(p, t_end)
            return p["survived"] and abs(x) < 90 and y > q_safe

        narrow = VGroup(*[particle(p, P.ORANGE) for p in d["narrow"]])
        broad = VGroup(*[particle(p, P.TEAL) for p in d["broad"]])
        nq, bq = d["narrow_q"], d["broad_q"]
        legend = VGroup(
            layout.label(f"narrow disk: starts {nq[0]:.0f} to {nq[1]:.0f} AU", font_size=17,
                         color=P.ORANGE),
            layout.label(f"broad disk: starts {bq[0]:.0f} to {bq[1]:.0f} AU", font_size=17,
                         color=P.TEAL),
            layout.label("red ×: thrown out", font_size=17, color=P.RED),
            layout.label(f"faded: knocked away from {a_p:.0f} AU", font_size=17, color=P.FG),
        ).arrange(DOWN, buff=0.14, aligned_edge=LEFT)
        legend.next_to(ax, RIGHT, buff=0.45).align_to(ax, UP)
        t_lab = always_redraw(lambda: layout.label(
            f"{clock.get_value():4.0f} million years", font_size=20, color=P.FG, weight="BOLD")
            .next_to(legend, DOWN, buff=0.35).align_to(legend, LEFT))
        self.play(FadeIn(legend), FadeIn(t_lab), FadeIn(narrow), FadeIn(broad), run_time=0.8)
        cap = layout.say(self, "Two starting disks: one hugging Neptune, one spread far outward.",
                         cap, hold=False)
        self.play(clock.animate.set_value(0.12 * t_end), run_time=3.0,
                  rate_func=rate_functions.linear)
        cap = layout.say(self, "Neptune scatters the narrow disk. The broad one drifts along "
                         "the curves.", cap, hold=False)
        self.play(clock.animate.set_value(t_end), run_time=6.5, rate_func=rate_functions.linear)

        # ---- 3. who ends on the safe lined-up loops ---------------------
        n_safe = sum(ends_safe(p) for p in d["narrow"])
        b_safe = sum(ends_safe(p) for p in d["broad"])
        ended = paper.result_readout(
            f"lined up and beyond {q_safe:.0f} AU",
            f"narrow {n_safe} of {len(d['narrow'])}\nbroad {b_safe} of {len(d['broad'])}",
            color=P.GREEN).scale(0.8)
        ended[1][0].set_color(P.FG)
        ended.next_to(t_lab, DOWN, buff=0.35).align_to(legend, LEFT)
        cap = layout.say(self, "Only the broad disk leaves lined-up orbits that far from the Sun.",
                         cap, hold=False)
        self.play(FadeIn(ended, shift=UP * 0.1), safe_paths.animate.set_stroke(width=4.0),
                  run_time=1.0)
        reference = VGroup(
            layout.label(f"paper, {d['published_run_gyr']:.0f} Gyr: aligned survivors",
                         font_size=16, color=P.SUBTLE),
            layout.label(
                f"narrow {100*d['published_narrow_aligned_survivor_fraction']:.2f}%  |  "
                f"broad {100*d['published_broad_aligned_survivor_fraction']:.2f}%",
                font_size=16, color=P.FG),
            layout.label("detectable broad-population medians:", font_size=16, color=P.SUBTLE),
            layout.label(
                f"opposite {d['published_broad_detectable_antialigned_median_q_au']:.0f} AU; "
                f"aligned {d['published_broad_detectable_aligned_median_q_au']:.0f} AU",
                font_size=16, color=P.FG),
        ).arrange(DOWN, buff=0.09, aligned_edge=LEFT)
        reference.next_to(ended, DOWN, buff=0.22).align_to(legend, LEFT)
        self.play(FadeOut(nep_lab), FadeIn(reference), run_time=0.6)
        cap = layout.say(self, "The paper follows whole populations much longer; these counts are not equivalent.", cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "The lined-up cluster needs orbits that began far beyond Neptune.", settle=1.0)
