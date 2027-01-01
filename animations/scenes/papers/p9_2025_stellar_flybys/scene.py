"""Hu, Huang, Gladman & Zhu (2025) -- early stellar flybys are unlikely.

A passing star can lift perihelia and make sednoids, but it must also leave
them at low inclination (i < 30 deg) and apsidally aligned. Only two families
of encounter orientation do that: a star passing in the plane of the disk, or
one crossing it perpendicularly with its periastron on the ecliptic. The scene
throws the crate's random orientations onto an equal-area map and keeps the
ones inside the crate's acceptance bands, then shows how often the birth
cluster delivers any pass inside 1000 AU, and multiplies the factors out.
Data: anim.json -> papers -> p9-2025-stellar-flybys.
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
    LaggedStart,
    Line,
    Polygon,
    Rectangle,
    Scene,
    TransformFromCopy,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2025-stellar-flybys"


def pct(x):
    return f"{100 * x:.1f}%" if x < 0.01 else f"{100 * x:.0f}%"


class StellarFlybys2025(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        cl = d["cluster"]
        n_all, n_ok = d["n_orientations"], d["n_accepted"]

        self.add(paper.scene_header(CRATE))

        # 1. every direction a star could come from, on an equal-area map
        W, H = 7.2, 3.9
        x0, y0 = -4.4, -1.45

        def p(w_deg, cos_i):
            return np.array([x0 + W * w_deg / 360.0, y0 + H * (cos_i + 1) / 2, 0.0])

        box = Rectangle(width=W, height=H, color=P.MUTED, stroke_width=1.3)
        box.move_to(p(180, 0))
        xt = VGroup(*[layout.label(f"{w}°", font_size=16, color=P.SUBTLE)
                      .next_to(p(w, -1), DOWN, buff=0.12) for w in (0, 90, 180, 270, 360)])
        xl = layout.label("direction of the star's closest approach", font_size=17)
        xl.next_to(p(180, -1), DOWN, buff=0.52)
        reversed_lab = VGroup(layout.label("in the plane,", font_size=16, color=P.SUBTLE),
                              layout.label("reversed", font_size=16, color=P.SUBTLE))
        reversed_lab.arrange(DOWN, buff=0.06, aligned_edge=RIGHT)
        yt = VGroup(
            layout.label("in the plane", font_size=16, color=P.SUBTLE)
            .next_to(p(0, 1), LEFT, buff=0.14),
            layout.label("square-on", font_size=16, color=P.SUBTLE)
            .next_to(p(0, 0), LEFT, buff=0.14),
            reversed_lab.next_to(p(0, -1), LEFT, buff=0.14, aligned_edge=DOWN),
        )
        yl = layout.label("tilt of the star's path", font_size=17).rotate(np.pi / 2)
        yl.next_to(yt, LEFT, buff=0.15)

        # the crate's acceptance bands. The in-plane band is the top and bottom
        # tolerance-wide strips, under 1% of the map's height on this equal-area
        # scale, so each is drawn as a heavy line along the edge.
        c_top = np.cos(np.radians(d["coplanar_tol_deg"]))
        s_half = np.sin(np.radians(d["symmetric_tol_deg"]))
        w_half = d["symmetric_tol_deg"]
        plane_bands = VGroup(*[
            Line(p(0, 0.5 * (lo + hi)), p(360, 0.5 * (lo + hi)), color=P.TEAL, stroke_width=6)
            for lo, hi in ((c_top, 1.0), (-1.0, -c_top))])
        square_bands = VGroup()
        for wc in (0.0, 180.0, 360.0):
            lo_w, hi_w = max(0.0, wc - w_half), min(360.0, wc + w_half)
            a, b = p(lo_w, -s_half), p(hi_w, s_half)
            square_bands.add(Polygon(a, [b[0], a[1], 0], b, [a[0], b[1], 0], color=P.TEAL,
                                     stroke_width=2).set_fill(P.TEAL, opacity=0.3))
        plane_note = layout.label("stays in the disk's plane", font_size=16, color=P.TEAL)
        plane_note.next_to(p(360, 1), RIGHT, buff=0.25)
        square_note = VGroup(
            layout.label("square-on, with its closest", font_size=16, color=P.TEAL),
            layout.label("approach in the disk's plane", font_size=16, color=P.TEAL),
        ).arrange(DOWN, buff=0.08, aligned_edge=LEFT).next_to(p(360, 0), RIGHT, buff=0.25)

        dots_ok, dots_bad = VGroup(), VGroup()
        for o in d["orientations"]:
            dot = Dot(p(o["arg_peri_deg"], o["cos_i"]), radius=0.028)
            if o["band"] == "rejected":
                dots_bad.add(dot.set_color(P.SUBTLE))
            else:
                dots_ok.add(dot.set_color(P.TEAL).scale(1.5).set_z_index(3))

        self.play(FadeIn(box), FadeIn(xt), FadeIn(xl), FadeIn(yt), FadeIn(yl), run_time=0.8)
        cap = layout.say(self, f"{n_all} random directions a passing star could take", hold=False)
        self.play(LaggedStart(FadeIn(dots_bad, lag_ratio=0.002), FadeIn(dots_ok, lag_ratio=0.02),
                              lag_ratio=0.3), run_time=2.6)
        cap = layout.say(self, "Only two kinds of pass leave the sednoids flat and aligned", cap,
                         hold=False)
        self.play(Create(plane_bands), FadeIn(plane_note), run_time=1.3)
        self.play(FadeIn(square_bands), FadeIn(square_note), run_time=1.3)
        self.wait(1.0)
        tally = paper.result_readout("directions that work", f"{n_ok} of {n_all}", color=P.TEAL)
        tally.move_to([4.95, -0.95, 0])
        cap = layout.say(self, f"That leaves {n_ok} of the {n_all}: about "
                         f"{pct(d['sampled_fraction'])}", cap, hold=False)
        self.play(dots_bad.animate.set_opacity(0.15), FadeIn(tally), run_time=1.4)
        self.wait(1.8)

        # 2. how often does the birth cluster deliver a pass inside 1000 AU?
        q = np.array(d["q_grid_au"])
        qmax = d["q_star_max_au"]
        plot = Plot((0, 3000), (0, 1), [0, 1000, 2000, 3000], [0, 0.25, 0.5, 0.75, 1],
                    "closest approach of the passing star  (AU)", "chance of at least one pass",
                    width=6.2, height=3.7, centre=(-2.2, 0.55),
                    y_fmt=lambda v: f"{100 * v:.0f}%")
        fiducial = cl["density_per_pc3"]
        curves, tags = VGroup(), VGroup()
        for c in d["p_vs_q"]:
            main = c["density_per_pc3"] == fiducial
            col = P.ORANGE if main else P.SUBTLE
            curves.add(plot.curve(q, c["p"], col, stroke_width=3.4 if main else 2.0))
            tags.add(layout.label(f"{c['density_per_pc3']:.0f} stars/pc³", font_size=16, color=col)
                     .next_to(plot.p(q[-1], c["p"][-1]), RIGHT, buff=0.12))
        mark = plot.vline(qmax, P.FG, stroke_width=2.0)
        mark_lab = layout.label(f"{qmax:.0f} AU", font_size=16, color=P.FG)
        mark_lab.next_to(plot.p(qmax, 1), UP, buff=0.1)
        hit = Dot(plot.p(qmax, d["p_encounter"]), radius=0.09, color=P.ORANGE).set_z_index(4)
        stay = VGroup(
            layout.label(f"cluster stars drift at {cl['velocity_dispersion_kms']:.0f} km/s",
                         font_size=16, color=P.SUBTLE),
            layout.label(f"and the Sun stays {cl['residence_myr']:.0f} Myr", font_size=16,
                         color=P.SUBTLE),
        ).arrange(DOWN, buff=0.1).move_to([4.95, -1.75, 0])
        self.play(FadeOut(VGroup(box, xt, xl, yt, yl, plane_bands, square_bands, plane_note,
                                 square_note, dots_ok, dots_bad)),
                  tally.animate.move_to([4.95, 1.75, 0]), run_time=0.6)
        self.play(FadeIn(plot), FadeIn(stay), run_time=0.6)
        cap = layout.say(self, "The Sun's birth cluster must also send a star close enough", cap,
                         hold=False)
        self.play(*[Create(c) for c in curves], run_time=2.2)
        self.play(FadeIn(tags), run_time=0.5)
        near = paper.result_readout(f"a star within {qmax:.0f} AU", pct(d["p_encounter"]),
                                    color=P.ORANGE)
        near.move_to([4.95, -0.2, 0])
        cap = layout.say(self, f"Within {qmax:.0f} AU, the chance is {pct(d['p_encounter'])}", cap,
                         hold=False)
        self.play(Create(mark), FadeIn(mark_lab), FadeIn(hit), run_time=0.8)
        self.play(FadeIn(near), run_time=0.6)
        self.wait(1.8)

        # 3. multiply it out, on a log scale
        steps = [
            ("every young Sun", None, 1.0, P.SUBTLE),
            (f"a star passes within {qmax:.0f} AU", None, d["p_encounter"], P.ORANGE),
            ("from a direction that works", f"× {pct(d['f_geometry'])} of directions",
             d["p_after_geometry"], P.TEAL),
            ("and it makes enough sednoids", f"× {pct(d['f_success'])} assumed",
             d["p_total"], P.FG),
        ]
        lx0, lx1 = -2.9, 2.3
        lo_log = -3.0
        base_y = -1.75

        def bx(v):
            return lx0 + (lx1 - lx0) * (np.log10(v) - lo_log) / (0 - lo_log)

        rows = VGroup()
        for k, (name, note, v, col) in enumerate(steps):
            y = 2.0 - 1.05 * k
            bar = Polygon([lx0, y - 0.26, 0], [bx(v), y - 0.26, 0], [bx(v), y + 0.26, 0],
                          [lx0, y + 0.26, 0], stroke_width=0).set_fill(col, opacity=0.75)
            lab = layout.label(name, font_size=18, color=P.FG)
            if note:
                lab = VGroup(lab, layout.label(note, font_size=16, color=col))
                lab.arrange(DOWN, buff=0.07, aligned_edge=RIGHT)
            lab.next_to([lx0, y, 0], LEFT, buff=0.25)
            val = layout.label(pct(v), font_size=20, color=col, weight="BOLD")
            val.next_to([bx(v), y, 0], RIGHT, buff=0.15)
            rows.add(VGroup(bar, lab, val))
        axis = Line([lx0, base_y, 0], [lx1, base_y, 0], color=P.MUTED, stroke_width=1.3)
        ticks = VGroup()
        for v in (0.001, 0.01, 0.1, 1.0):
            ticks.add(Line([bx(v), base_y, 0], [bx(v), base_y - 0.08, 0], color=P.MUTED,
                           stroke_width=1.3))
            ticks.add(layout.label(pct(v), font_size=16, color=P.SUBTLE)
                      .next_to([bx(v), base_y - 0.08, 0], DOWN, buff=0.1))
        limit = d["published_max"]
        ceiling = DashedLine([bx(limit), base_y, 0], [bx(limit), 2.45, 0], color=P.FG,
                             stroke_width=2)
        ceil_lab = layout.label(f"paper: at most {pct(limit)}", font_size=16, color=P.FG)
        ceil_lab.next_to(ceiling.get_end(), UP, buff=0.08)

        self.play(FadeOut(VGroup(plot, curves, tags, mark, mark_lab, hit, stay)), run_time=0.5)
        self.play(FadeIn(axis), FadeIn(ticks), FadeIn(rows[0]), run_time=0.6)
        cap = layout.say(self, "Multiply the chances together", cap, hold=False)
        used = {1: near, 2: tally}
        for k in range(1, len(rows)):
            self.play(TransformFromCopy(rows[k - 1][0], rows[k][0]), FadeIn(rows[k][1:]),
                      *([FadeOut(used[k])] if k in used else []), run_time=1.1)
        self.wait(0.6)
        cap = layout.say(self, f"The paper's own ceiling is {pct(limit)}", cap, hold=False)
        self.play(Create(ceiling), FadeIn(ceil_lab), run_time=0.8)
        self.wait(1.5)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"A flyby that fits everything: about {pct(d['p_total'])} here, "
            f"at most {pct(limit)} in the paper.", settle=1.2)
