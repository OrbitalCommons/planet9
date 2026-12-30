"""Socas-Navarro & Trujillo (2025) -- a targeted, parallax-based search for
Planet Nine.

Two images of the same 98 square-degree field on consecutive nights. Earth
moves 0.017 AU in a day, so a planet several hundred AU away shifts by a few
arcseconds against the stars, 20-30 times more than its own orbital drift. The
crate computes that shift; the field size, depth and seeing are the paper's.
Everything is from anim.json -> papers -> p9-2025-parallax-search.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Arrow,
    Circle,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    GrowArrow,
    GrowFromEdge,
    Line,
    Rectangle,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, widgets
from p9_manim.plot import Plot

CRATE = "p9-2025-parallax-search"


def rows(items, font_size=17, buff=0.16):
    g = VGroup(*[layout.label(t, font_size=font_size, color=c) for t, c in items])
    return g.arrange(DOWN, buff=buff, aligned_edge=LEFT)


class ParallaxSearch2025(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pub = d["published"]
        lo, hi = pub["nightly_arcsec"]
        d_near, d_far = d["distance_for_shift"]

        self.add(paper.scene_header(CRATE))

        # 1. one night of motion against distance
        dist = np.array(d["distance_au"])
        x_lo, x_hi = 300, 1000
        pl = Plot([x_lo, x_hi], [0, 12], [300, 500, 700, 900], [0, 3, 6, 9, 12],
                  "distance from the Sun (AU)", "shift in one night (arcsec)", width=6.8,
                  height=4.2, centre=(-1.9, 0.5))
        par = pl.curve(dist, d["net_arcsec"], P.ORANGE)
        orb = pl.curve(dist, d["orbital_arcsec"], P.BLUE)
        band = pl.band(x_lo, x_hi, lo, hi, P.PURPLE, opacity=0.22)
        edges = VGroup(pl.vline(d_near, P.PURPLE, y_from=0, y_to=hi, stroke_width=2),
                       pl.vline(d_far, P.PURPLE, y_from=0, y_to=lo, stroke_width=2))
        r_lo, r_hi = pub["ratio"]
        key_par = rows([("shift seen from Earth", P.ORANGE)])
        key_orb = rows([
            ("the planet's own motion:", P.BLUE),
            (f"{d['ratio_500']:.0f} times smaller", P.BLUE),
            (f"paper: {r_lo:.0f} to {r_hi:.0f} times", P.FG),
        ], buff=0.1)
        note = rows([
            (f"paper: window {lo:.0f}″ to {hi:.0f}″:", P.PURPLE),
            (f"planets at {d_near:.0f} to {d_far:.0f} AU", P.PURPLE),
        ], buff=0.1)
        key = VGroup(key_par, key_orb, note).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        key.move_to([4.5, 1.2, 0])
        self.play(FadeIn(pl), run_time=0.8)
        cap = layout.say(self, "Overnight Earth moves, so a nearby planet shifts against "
                         "the stars", hold=False)
        self.play(Create(par), FadeIn(key_par), run_time=1.5)
        self.wait(1.6)
        cap = layout.say(self, "The planet's own orbital motion is tiny by comparison", cap,
                         hold=False)
        self.play(Create(orb), FadeIn(key_orb), run_time=1.2)
        self.wait(1.6)
        cap = layout.say(self, "So the search looks for a jump of a few arcseconds", cap,
                         hold=False)
        self.play(GrowFromEdge(band, LEFT), run_time=1.0)
        self.play(Create(edges), FadeIn(note), run_time=0.8)
        self.wait(1.8)

        # 2. the two nights, to scale
        scale = 0.62                      # scene units per arcsec
        seeing = pub["seeing_arcsec"]
        field = Rectangle(width=12.4, height=4.6, color=P.MUTED, stroke_width=1.2)
        field.set_fill("#16171f", opacity=1.0).move_to([0, 0.2, 0])
        pairs = VGroup()
        for au, shift, y in ((d["shift_500_distance_au"], d["shift_500"], 1.1),
                             (d["shift_700_distance_au"], d["shift_700"], -0.9)):
            a = np.array([-3.2, y, 0.0])
            b = a + RIGHT * shift * scale
            ghost = Circle(radius=0.5 * seeing * scale, color=P.BLUE, stroke_width=2)
            ghost.set_fill(P.BLUE, opacity=0.2).move_to(a)
            planet = Circle(radius=0.5 * seeing * scale, color=P.BLUE, stroke_width=2)
            planet.set_fill(P.BLUE, opacity=0.85).move_to(a)
            hop = Arrow(a, b, buff=0.38, color=P.ORANGE, stroke_width=3,
                        max_tip_length_to_length_ratio=0.1)
            tag = layout.label(f"{shift:.1f}″", font_size=20, color=P.ORANGE, weight="BOLD")
            tag.next_to(hop, UP, buff=0.1)
            who = layout.label(f"planet at {au:g} AU", font_size=17, color=P.FG)
            who.next_to(ghost, LEFT, buff=0.4)
            pairs.add(VGroup(ghost, planet, hop, tag, who, Dot(b).set_opacity(0)))
        n1 = layout.label("night 1", font_size=17, color=P.SUBTLE)
        n1.next_to(pairs[0][0], UP, buff=0.4)
        n2 = layout.label("night 2", font_size=17, color=P.SUBTLE)
        n2.next_to(pairs[0][5], UP, buff=0.4).set_y(n1.get_y())
        star = Dot([4.4, 0.6, 0], radius=0.5 * seeing * scale, color=P.FG).set_opacity(0.85)
        star_lab = layout.label("a star stays put", font_size=17, color=P.FG)
        star_lab.next_to(star, DOWN, buff=0.25)
        bar_arcsec = 5
        bar = Line([4.4 - 0.5 * bar_arcsec * scale, -1.2, 0],
                   [4.4 + 0.5 * bar_arcsec * scale, -1.2, 0], color=P.FG, stroke_width=2)
        bar_lab = layout.label(f"{bar_arcsec}″", font_size=17, color=P.FG)
        bar_lab.next_to(bar, DOWN, buff=0.1)
        self.play(FadeOut(VGroup(pl, par, orb, band, edges, key)), FadeOut(cap),
                  FadeIn(field), FadeIn(star), FadeIn(star_lab), Create(bar), FadeIn(bar_lab),
                  run_time=0.9)
        self.play(*[FadeIn(VGroup(p[0], p[1], p[4])) for p in pairs], FadeIn(n1), run_time=0.7)
        cap = layout.say(self, "One night later the planet sits several image widths away",
                         hold=False)
        self.play(FadeIn(n2), run_time=0.3)
        for p in pairs:
            self.play(p[1].animate.move_to(p[5].get_center()), GrowArrow(p[2]), run_time=1.3)
            self.play(FadeIn(p[3]), run_time=0.3)
        self.wait(2.0)

        # 3. how deep the two nights reach
        r = np.array(d["r_mags"])
        edges_h = np.arange(17.0, 26.01, 0.5)
        counts, _ = np.histogram(r, bins=edges_h)
        depth = pub["depth_r"]
        top = int(np.ceil(counts.max() / 100.0) * 100)
        ax3, labels3 = widgets.labeled_axes(
            [17, 26, 1], [0, top, top // 4], x_label="predicted r magnitude  (fainter →)",
            y_label="predicted planets", y_rotate=True, numbers=True, font_size=26,
            x_length=7.0, y_length=3.7, shift_down=-0.45)
        labels3[1].scale(1.15)
        VGroup(ax3, labels3).shift(LEFT * 2.2)
        centres = 0.5 * (edges_h[:-1] + edges_h[1:])
        seen = np.where(centres < depth, counts, 0)
        bars_seen = widgets.histogram(ax3, edges_h, seen, color=P.PURPLE, opacity=0.7)
        bars_rest = widgets.histogram(ax3, edges_h, counts - seen, color=P.TEAL, opacity=0.55)
        mark = widgets.marker_line(ax3, depth, (0, top), f"paper: depth r = {depth:.1f}",
                                   font_size=17, side=UP)
        key3 = VGroup(
            rows([(f"{100 * d['bright_fraction']:.0f}% of predictions", P.PURPLE),
                  ("are bright enough", P.PURPLE)], buff=0.1),
            rows([("too faint for this search", P.TEAL)]),
            rows([(f"paper: {pub['area_deg2']:.0f} square degrees,", P.FG),
                  (f"{100 * d['sky_fraction']:.2f}% of the sky", P.FG)], buff=0.1),
        ).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        key3.move_to([4.5, 1.0, 0])
        self.play(FadeOut(VGroup(field, pairs, n1, n2, star, star_lab, bar, bar_lab)),
                  FadeOut(cap), FadeIn(ax3), FadeIn(labels3), run_time=0.9)
        self.play(FadeIn(bars_seen, lag_ratio=0.1), FadeIn(bars_rest, lag_ratio=0.1),
                  run_time=1.4)
        cap = layout.say(self, "Nothing in the field made that jump", hold=False)
        self.play(Create(mark), FadeIn(key3[0]), FadeIn(key3[1]), run_time=0.9)
        self.play(FadeIn(key3[2]), run_time=0.5)
        self.wait(2.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Two nights are enough, but only for a bright planet in a small field.",
            settle=1.0)
