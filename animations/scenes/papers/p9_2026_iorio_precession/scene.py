"""Iorio (2026) -- has Saturn left room for Planet Nine and its smaller cousins?

Cassini pinned Saturn's orbit to metres. A distant planet's tide would make
that orbit precess, faster the closer the planet is, so the uncertainties of
Saturn's precessions bound where Planet Nine, Planet X and Planet Y can be.
The paper uses all of Saturn's orbital rates at once; the reproduction crate
carries the perihelion precession alone.

Everything drawn comes from anim.json -> papers -> p9-2026-iorio-precession:
the bound in the mass-distance plane, each candidate's reach from perihelion to
aphelion, and Saturn's induced precession against Planet Nine's true anomaly;
the paper's bound and allowed ranges appear as labelled comparisons.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    DashedLine,
    DashedVMobject,
    Dot,
    FadeIn,
    FadeOut,
    LaggedStart,
    Line,
    Polygon,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, timing
from p9_manim.plot import Plot

CRATE = "p9-2026-iorio-precession"


def key_row(swatch, text, color):
    return VGroup(swatch, layout.label(text, font_size=16, color=color)).arrange(RIGHT, buff=0.18)


class Iorio2026(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        cases, pub, edge = d["cases"], d["published"], d["boundary"]
        bound = d["bound_mas_cy"]

        self.add(paper.scene_header(CRATE))

        # 1. the bound in the mass-distance plane, and what each candidate spans
        x0, x1, y0, y1 = 30.0, 1000.0, 0.03, 15.0
        ax = Plot((x0, x1), (y0, y1), [30, 100, 300, 1000], [0.03, 0.1, 0.3, 1, 3, 10],
                  "distance from the Sun  (AU)", "mass  (Earth masses)",
                  width=7.4, height=4.2, centre=(-1.9, 0.4), x_log=True, y_log=True)
        mass = np.array(edge["mass_earth"])
        dist = np.array(edge["distance_au"])
        keep = (mass >= y0) & (mass <= y1)
        wall = ax.curve(dist[keep], mass[keep], P.RED)
        shade = Polygon(ax.p(x0, mass[keep][0]),
                        *[ax.p(x, m) for x, m in zip(dist[keep], mass[keep])],
                        ax.p(x0, mass[keep][-1]), stroke_width=0).set_fill(P.RED, opacity=0.14)
        paper_wall = DashedVMobject(
            ax.curve(np.array(edge["published_bound_distance_au"])[keep], mass[keep], P.FG,
                     stroke_width=2.0)[0], num_dashes=40)
        key = VGroup(
            key_row(Line(LEFT * 0.22, RIGHT * 0.22, color=P.RED, stroke_width=3),
                    f"bound used here: {bound:g} mas per century", P.RED),
            key_row(DashedLine(LEFT * 0.22, RIGHT * 0.22, color=P.FG, stroke_width=2),
                    f"the paper's bound: {pub['bound_mas_cy']:g}", P.FG),
            key_row(Line(LEFT * 0.22, RIGHT * 0.22, color=P.TEAL, stroke_width=6),
                    "part of an orbit Saturn allows", P.TEAL),
            key_row(Line(LEFT * 0.22, RIGHT * 0.22, color=P.RED, stroke_width=6),
                    "part it rules out", P.RED),
        ).arrange(DOWN, buff=0.2, aligned_edge=LEFT)
        key.move_to([4.55, -0.55, 0])

        self.play(FadeIn(ax), run_time=0.8)
        cap = layout.say(self, "In the red zone a planet would turn Saturn's orbit faster than "
                         "Cassini saw.", hold=False)
        self.play(Create(wall), FadeIn(shade), FadeIn(key[0]), run_time=1.6)
        self.play(Create(paper_wall), FadeIn(key[1]), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.3, extra=-1.0)

        rows = VGroup()
        survivors = {}
        for c in cases:
            q, big_q, r_crit, m = (c["perihelion_au"], c["aphelion_au"],
                                   c["critical_distance_au"], c["mass_earth"])
            cut = min(max(r_crit, q), big_q)
            row = VGroup()
            if cut > q:
                row.add(Line(ax.p(q, m), ax.p(cut, m), color=P.RED, stroke_width=6))
            if cut < big_q:
                survivors[c["name"]] = Line(ax.p(cut, m), ax.p(big_q, m), color=P.TEAL,
                                            stroke_width=6)
                row.add(survivors[c["name"]])
            lab = layout.label(c["name"], font_size=16)
            if big_q > 2.0 * q:
                # a long, far-reaching orbit: name it past its aphelion
                lab.next_to(ax.p(big_q, m), RIGHT, buff=0.14)
            elif r_crit <= q:
                # wholly allowed: the space to its right is clear of the bound
                lab.next_to(ax.p(big_q, m), RIGHT, buff=0.14)
            elif cut < big_q:
                lab.next_to(ax.p(q, m), LEFT, buff=0.14)
            else:
                lab.next_to(ax.p(big_q, m), UP, buff=0.12).align_to(ax.p(big_q, m), RIGHT)
            row.add(lab)
            rows.add(row)
        cap = layout.say(self, "Each bar is one candidate orbit, from its nearest point to its "
                         "farthest.", cap, hold=False)
        self.play(LaggedStart(*[FadeIn(r, shift=RIGHT * 0.15) for r in rows], lag_ratio=0.5),
                  FadeIn(key[2]), FadeIn(key[3]), run_time=3.2)
        timing.hold_to_read(self, cap, settle=0.0, extra=-2.0)
        cap = layout.say(self, "Only the teal stretch of each orbit is still allowed.", cap)

        # at the paper's tighter bound the reproduction closes Planet X too
        px = next(c for c in cases if c["name"].startswith("Planet X"))
        closes = px["critical_distance_paper_bound_au"] >= px["aphelion_au"]
        if closes:
            cap = layout.say(self, "At the paper's tighter bound, Planet X loses its last "
                             "stretch.", cap, hold=False)
            if px["name"] in survivors:
                self.play(survivors[px["name"]].animate.set_color(P.RED), run_time=1.0)
        else:
            cap = layout.say(self, "Even at the paper's tighter bound, Planet X keeps a "
                             "stretch here.", cap, hold=False)
        timing.hold_to_read(self, cap, settle=0.4)

        # 2. Planet Nine: Saturn's precession against where the planet is
        nines = [c for c in cases if c["published_allowed_deg"] is not None]
        shades = (P.BLUE, P.ORANGE)
        ax2 = Plot((0, 360), (0.05, 10), list(range(0, 361, 60)), [0.1, 0.3, 1, 3, 10],
                   "where Planet Nine is on its orbit  (0° = nearest the Sun)",
                   "Saturn's turning  (mas per century)",
                   width=8.2, height=3.0, centre=(-1.4, -0.15), y_log=True, x_fmt="{:g}°")
        curves = VGroup(*[ax2.curve(c["f_deg"], c["rate_mas_cy"], color, stroke_width=3.2)
                          for c, color in zip(nines, shades)])
        right = ax2.p(360, bound)[0]
        limit = Line(ax2.p(0, bound), ax2.p(360, bound), color=P.RED, stroke_width=2.5)
        limit_p = DashedLine(ax2.p(0, pub["bound_mas_cy"]), ax2.p(360, pub["bound_mas_cy"]),
                             color=P.FG, stroke_width=2)
        limit_lab = layout.label(f"bound used here: {bound:g}", font_size=16, color=P.RED)
        limit_lab.next_to(ax2.p(360, bound), RIGHT, buff=0.2).shift(UP * 0.12)
        limit_p_lab = layout.label(f"the paper's bound: {pub['bound_mas_cy']:g}", font_size=16)
        limit_p_lab.next_to(ax2.p(360, pub["bound_mas_cy"]), RIGHT, buff=0.2).shift(DOWN * 0.14)

        # the allowed stretch of the orbit, one row per result, above the plot
        row_y = iter((2.85, 2.5, 2.05, 1.7))
        mine, theirs, drops = VGroup(), VGroup(), VGroup()
        for c, color in zip(nines, shades):
            lo, hi = c["allowed_from_deg"], c["allowed_to_deg"]
            plo, phi = c["published_allowed_deg"]
            y = next(row_y)
            bar = Line([ax2.p(lo, bound)[0], y, 0], [ax2.p(hi, bound)[0], y, 0], color=color,
                       stroke_width=6)
            lab = layout.label(f"{c['mass_earth']:g} M⊕ here: {lo:.0f}° to {hi:.0f}°",
                               font_size=16, color=color)
            lab.move_to([right + 0.2, y, 0], aligned_edge=LEFT)
            mine.add(VGroup(bar, lab))
            for edge_deg in (lo, hi):
                drops.add(DashedLine([ax2.p(edge_deg, bound)[0], y, 0], ax2.p(edge_deg, bound),
                                     color=color, stroke_width=1.4).set_stroke(opacity=0.6))
            y = next(row_y)
            bar = Line([ax2.p(plo, bound)[0], y, 0], [ax2.p(phi, bound)[0], y, 0], color=P.FG,
                       stroke_width=6)
            lab = layout.label(f"paper: {plo:.0f}° to {phi:.0f}°", font_size=16)
            lab.move_to([right + 0.2, y, 0], aligned_edge=LEFT)
            theirs.add(VGroup(bar, lab))

        self.play(FadeOut(VGroup(ax, wall, shade, paper_wall, key, rows)), FadeOut(cap),
                  FadeIn(ax2), run_time=0.9)
        cap = layout.say(self, "Planet Nine pulls hardest on Saturn when it is nearest the Sun.",
                         hold=False)
        self.play(Create(curves), run_time=2.0)
        self.play(Create(limit), FadeIn(limit_lab), Create(limit_p), FadeIn(limit_p_lab),
                  run_time=1.0)

        # the lighter planet rides its curve for the rest of the scene: teal
        # where Saturn allows it, red where it does not
        f_deg, rate = np.array(nines[0]["f_deg"]), np.array(nines[0]["rate_mas_cy"])
        probe = Dot(ax2.p(f_deg[0], rate[0]), radius=0.1, color=P.RED).set_z_index(5)
        probe.at_deg = 0.0

        def ride(m, dt):
            m.at_deg = (m.at_deg + dt * 360.0 / 8.0) % 360.0
            now = float(np.interp(m.at_deg, f_deg, rate))
            m.move_to(ax2.p(m.at_deg, now)).set_color(P.TEAL if now < bound else P.RED)

        probe.add_updater(ride)
        self.add(probe)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.5)
        cap = layout.say(self, "Only on the far side of its orbit does it slip under the bound.",
                         cap, hold=False)
        self.play(LaggedStart(*[Create(x) for x in drops], lag_ratio=0.2),
                  LaggedStart(*[FadeIn(m) for m in mine], lag_ratio=0.5), run_time=2.2)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.0)
        cap = layout.say(self, "The paper uses all of Saturn's orbit and allows a narrower "
                         "stretch.", cap, hold=False)
        self.play(LaggedStart(*[FadeIn(t) for t in theirs], lag_ratio=0.5), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0.3)
        self.play(FadeOut(cap), run_time=0.3)

        light = nines[0]
        layout.show_takeaway(
            self, f"Saturn keeps a {light['mass_earth']:g} M⊕ Planet Nine beyond "
                  f"{d['p9_light_min_distance_au']:.0f} AU here, "
                  f"{pub['p9_light_min_distance_au']:.0f} AU in the paper.", settle=1.5)
