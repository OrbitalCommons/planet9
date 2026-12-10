"""Sheppard & Trujillo (2016) -- new extreme trans-Neptunian objects.

The first new objects found after the Planet Nine proposal, by a survey built
to look for them. Two are detached and distant enough to join the clustered
sample: 2014 SR349 lines up with it, 2013 FT28 points the opposite way. In the
reproduction 2013 FT28's argument of perihelion also falls well outside the
group the six earlier orbits form, and the scene shows that as computed. A
third, 2014 FE72, reaches the outer Oort cloud. The orbits and the circular
statistics are the crate's own (anim.json -> papers -> p9-2016-sheppard-etnos).
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    AnnularSector,
    Circle,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    LaggedStart,
    Line,
    Rectangle,
    ReplacementTransform,
    Scene,
    VGroup,
    VMobject,
)

import p9_manim as P
from p9_manim import dataio, layout, ledger, paper, timing

CRATE = "p9-2016-sheppard-etnos"


class TopView:
    """The ecliptic plane seen from the north: AU -> scene units, turned by
    ``rotate_deg``."""

    def __init__(self, au_per_unit, sun_at, rotate_deg=0.0):
        self.k = 1.0 / au_per_unit
        self.sun_at = np.array(sun_at, dtype=float)
        t = np.deg2rad(rotate_deg)
        self.rot = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])

    def p(self, x, y):
        v = self.rot @ np.array([x, y])
        return self.sun_at + self.k * np.array([v[0], v[1], 0.0])

    def orbit(self, obj, color, width=2.2, opacity=1.0):
        m = VMobject(color=color, stroke_width=width)
        m.set_points_as_corners([self.p(x, y) for x, y, _ in obj["track"]])
        return m.set_stroke(opacity=opacity)

    def direction(self, lon_deg, length_au):
        t = np.deg2rad(lon_deg)
        return self.p(length_au * np.cos(t), length_au * np.sin(t))

    def aphelion(self, obj):
        far = max(obj["track"], key=lambda q: q[0] ** 2 + q[1] ** 2)
        return self.p(far[0], far[1])


def plate(label, buff=0.04):
    box = Rectangle(width=label.width + 2 * buff, height=label.height + 2 * buff,
                    stroke_width=0).move_to(label)
    return box.set_fill(P.BG, opacity=0.85)


def tagged(text, at, font_size=17, color=P.GREEN, weight="NORMAL"):
    lab = layout.label(text, font_size=font_size, color=color, weight=weight).move_to(at)
    return VGroup(plate(lab), lab)


def scale_bar(view, au, at):
    a = np.array(at, dtype=float)
    b = a + np.array([au * view.k, 0, 0])
    bar = VGroup(Line(a, b, color=P.MUTED, stroke_width=2),
                 Line(a + UP * 0.06, a + DOWN * 0.06, color=P.MUTED, stroke_width=2),
                 Line(b + UP * 0.06, b + DOWN * 0.06, color=P.MUTED, stroke_width=2))
    lab = layout.label(f"{au:,.0f} AU", font_size=16, color=P.FG).next_to(bar, DOWN, buff=0.08)
    return VGroup(bar, lab)


def ring(centre, radius, title, subtitle):
    """A compass rose for an orbital angle: 0 deg to the right, increasing
    anticlockwise, with a plain-words note on what the angle is measured from."""
    c = np.array(centre, dtype=float)
    g = VGroup(Circle(radius=radius, color=P.MUTED, stroke_width=1.5).move_to(c))
    for deg in (0, 90, 180, 270):
        u = np.array([np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg)), 0.0])
        g.add(Line(c + u * (radius - 0.08), c + u * (radius + 0.08), color=P.MUTED,
                   stroke_width=1.5))
        g.add(layout.label(f"{deg}°", font_size=16, color=P.FG)
              .move_to(c + u * (radius + 0.36)))
    g.add(layout.label(title, font_size=20, color=P.FG).move_to(c + UP * (radius + 1.02)))
    g.add(layout.label(subtitle, font_size=16, color=P.FG).move_to(c + UP * (radius + 0.68)))
    return g


def spoke(centre, radius, deg, color, width=2.5, opacity=1.0):
    c = np.array(centre, dtype=float)
    u = np.array([np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg)), 0.0])
    line = Line(c, c + u * radius, color=color, stroke_width=width).set_stroke(opacity=opacity)
    dot = Dot(c + u * radius, radius=0.06, color=color).set_opacity(opacity)
    return VGroup(line, dot)


def wedge(centre, radius, stats):
    """The six earlier orbits' group on a rose: mean +/- one circular spread."""
    lo = np.deg2rad(stats["mean_deg"] - stats["std_deg"])
    w = AnnularSector(inner_radius=0, outer_radius=radius, angle=np.deg2rad(2 * stats["std_deg"]),
                      start_angle=lo, color=P.GREEN, fill_opacity=0.18, stroke_width=0)
    return w.shift(np.array(centre, dtype=float))


def name_tag(centre, radius, deg, name):
    c = np.array(centre, dtype=float)
    u = np.array([np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg)), 0.0])
    side = RIGHT if u[0] >= 0 else LEFT
    lab = layout.label(name, font_size=17, color=P.GREEN, weight="BOLD")
    lab.next_to(c + u * (radius + 0.12), side, buff=0.1)
    if abs(u[0]) < 0.4:
        lab.shift(side * 0.45)
    else:
        lab.shift(UP * 0.24 * np.sign(u[1]))
    return VGroup(plate(lab), lab)


def offset(a, b):
    return abs((a - b + 180.0) % 360.0 - 180.0)


class SheppardEtnos2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        known = d["known"]
        new = d["new"]
        members = [o for o in new if o["in_sample"]]
        sr349 = next(o for o in new if o["name"] == "2014 SR349")
        ft28 = next(o for o in new if o["anti_aligned"])
        fe72 = next(o for o in new if o["outer_oort"])
        turn = -d["varpi_before"]["mean_deg"]
        published_ft28 = float(ledger.entry(CRATE)["result"]["published"])

        self.add(paper.scene_header(CRATE))

        # 1. the known cluster, and the two new members
        near = TopView(au_per_unit=200.0, sun_at=(-0.8, 0.3, 0.0), rotate_deg=turn)
        sun = Dot(near.sun_at, radius=0.06, color=P.SUN).set_z_index(5)
        old = VGroup(*[near.orbit(o, P.GREEN, width=1.6, opacity=0.45) for o in known])
        fresh = VGroup(*[near.orbit(o, P.GREEN, width=3.2) for o in members])
        bar = scale_bar(near, 500.0, (-6.3, -2.25, 0))
        n_word = layout.count_word(d["n_before"])
        old_lab = layout.label(f"the {n_word} orbits of early 2016", font_size=17,
                               color=P.GREEN)
        old_lab.move_to([-5.0, 2.8, 0])
        self.play(FadeIn(sun), FadeIn(bar))
        cap = layout.say(self, f"Early 2016: {n_word} distant orbits, perihelia all on one side",
                         hold=False)
        self.play(LaggedStart(*[Create(o) for o in old], lag_ratio=0.15), FadeIn(old_lab),
                  run_time=2.0)
        timing.hold_to_read(self, cap, settle=0.2)

        header = ["new object", "a (AU)", "q (AU)", "tilt"]
        table = VGroup()
        for r, row in enumerate([header] + [
                [o["name"], f"{o['a']:,.0f}", f"{o['q']:.0f}", f"{o['i_deg']:.0f}°"]
                for o in new]):
            joins = r > 0 and new[r - 1]["in_sample"]
            colour = P.GREEN if joins else P.FG
            for c, text in enumerate(row):
                cell = layout.label(text, font_size=17, color=colour,
                                    weight="BOLD" if (joins or r == 0) else "NORMAL")
                x = 2.95 + [0.0, 2.35, 3.2, 3.85][c]
                cell.move_to([x, 2.7 - 0.38 * r, 0], aligned_edge=LEFT if c == 0 else RIGHT)
                table.add(cell)
        note = layout.label(
            "green: clustering sample",
            font_size=16, color=P.FG)
        note.next_to(table, DOWN, buff=0.2, aligned_edge=LEFT)
        names = VGroup(
            tagged("2014 SR349", near.aphelion(sr349) + UP * 0.25 + LEFT * 0.3, weight="BOLD"),
            tagged("2013 FT28", near.aphelion(ft28) + DOWN * 0.42 + LEFT * 0.35, weight="BOLD"),
        )
        cap = layout.say(self, f"2014 SR349 joins the cluster; 2013 FT28 points "
                               f"{d['ft28_offset_deg']:.0f}° away from it", cap, hold=False)
        self.play(FadeIn(table, lag_ratio=0.02), FadeIn(note), run_time=0.8)
        self.play(LaggedStart(*[Create(o) for o in fresh], lag_ratio=0.5), run_time=2.2)
        self.play(FadeIn(names), run_time=0.6)
        timing.hold_to_read(self, cap, settle=0.3)

        # 2. zoom out: the outer Oort cloud object
        far = TopView(au_per_unit=620.0, sun_at=(3.2, 1.9, 0.0), rotate_deg=turn)
        old_far = VGroup(*[far.orbit(o, P.GREEN, width=1.2, opacity=0.45) for o in known])
        fresh_far = VGroup(*[far.orbit(o, P.GREEN, width=2.0) for o in members])
        sun_far = Dot(far.sun_at, radius=0.05, color=P.SUN).set_z_index(5)
        bar_far = scale_bar(far, 2000.0, (2.6, -2.25, 0))
        big = far.orbit(fe72, P.GREEN, width=3.2)
        aph = max(np.hypot(x, y) for x, y, _ in fe72["track"])
        big_lab = VGroup(
            layout.label("2014 FE72", font_size=20, color=P.GREEN, weight="BOLD"),
            layout.label(f"a = {fe72['a']:,.0f} AU,  perihelion {fe72['q']:.0f} AU",
                         font_size=18, color=P.GREEN),
            layout.label(f"reaches {aph:,.0f} AU from the Sun", font_size=18, color=P.GREEN),
        ).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
        big_lab.move_to([-4.2, 1.6, 0])
        self.play(FadeOut(VGroup(table, note, names, old_lab, cap)), run_time=0.6)
        self.play(ReplacementTransform(old, old_far), ReplacementTransform(fresh, fresh_far),
                  ReplacementTransform(sun, sun_far), FadeOut(bar), FadeIn(bar_far),
                  run_time=1.6)
        cap = layout.say(self, "2014 FE72 reaches the outer Oort cloud, yet stays beyond "
                               "Neptune", hold=False)
        self.play(Create(big), FadeIn(big_lab), run_time=2.2)
        timing.hold_to_read(self, cap, settle=0.3)
        self.play(FadeOut(VGroup(old_far, fresh_far, sun_far, bar_far, big, big_lab, cap)))

        # 3. the two angles, one at a time: longitude, then argument of perihelion
        right, left, rad = (3.4, 0.0, 0.0), (-3.4, 0.0, 0.0), 1.45
        rose_v = ring(right, rad, "longitude of perihelion ϖ",
                      "measured from a fixed direction")
        rose_w = ring(left, rad, "argument of perihelion ω",
                      "measured from where the orbit crosses the ecliptic")
        vb, wb = d["varpi_before"], d["omega_before"]
        old_v = VGroup(*[spoke(right, rad, o["varpi_deg"], P.GREEN, 1.8, 0.45) for o in known])
        old_w = VGroup(*[spoke(left, rad, o["omega_deg"], P.GREEN, 1.8, 0.45) for o in known])
        new_v = VGroup(*[spoke(right, rad, o["varpi_deg"], P.GREEN, 3.5) for o in members])
        new_w = VGroup(*[spoke(left, rad, o["omega_deg"], P.GREEN, 3.5) for o in members])
        tags_v = VGroup(*[name_tag(right, rad, o["varpi_deg"], o["name"]) for o in members])
        tags_w = VGroup(*[name_tag(left, rad, o["omega_deg"], o["name"]) for o in members])
        ft28_w = offset(ft28["omega_deg"], wb["mean_deg"])
        stat_v = layout.label(
            f"2013 FT28: {d['ft28_offset_deg']:.0f}° from the group  "
            f"(paper: {published_ft28:.0f}°)", font_size=18, color=P.FG)
        stat_v.move_to([right[0], -2.3, 0])
        stat_w = layout.label(
            f"2013 FT28: {ft28_w:.0f}° from the group's {wb['mean_deg']:.0f}°",
            font_size=18, color=P.FG)
        stat_w.move_to([left[0], -2.3, 0])

        self.play(FadeIn(rose_v), FadeIn(old_v, lag_ratio=0.1), run_time=1.0)
        cap = layout.say(self, f"Shaded: where the {n_word} earlier perihelia point", hold=False)
        self.play(FadeIn(wedge(right, rad, vb)), run_time=0.8)
        timing.hold_to_read(self, cap, settle=0.1)
        cap = layout.say(self, "In ϖ, 2014 SR349 joins the group and 2013 FT28 flips "
                               "to the far side", cap, hold=False)
        self.play(FadeIn(new_v, lag_ratio=0.4), FadeIn(tags_v), run_time=1.2)
        self.play(FadeIn(stat_v))
        timing.hold_to_read(self, cap, settle=0.2)

        self.play(FadeIn(rose_w), FadeIn(old_w, lag_ratio=0.1), FadeIn(wedge(left, rad, wb)),
                  run_time=1.0)
        cap = layout.say(self, f"In ω, 2014 SR349 fits too, but 2013 FT28 lies {ft28_w:.0f}° "
                               f"outside the group", cap, hold=False)
        self.play(FadeIn(new_w, lag_ratio=0.4), FadeIn(tags_w), run_time=1.2)
        self.play(FadeIn(stat_w))
        timing.hold_to_read(self, cap, settle=0.3)
        self.play(FadeOut(cap), run_time=0.4)

        layout.show_takeaway(
            self, f"The sample grows from {d['n_before']} to {d['n_after']}, "
                  "and gains its first anti-aligned orbit.", settle=1.5)
