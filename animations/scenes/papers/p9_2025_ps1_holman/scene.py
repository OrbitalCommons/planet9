"""Holman et al. (2025) -- a Pan-STARRS search for distant planets, part 1.

A second, deeper pass through Pan-STARRS1: every exposure, linked into orbits
out to 1600 AU, with the detection efficiency measured by injecting synthetic
detections into the source catalogues. No planet. The scene scores the same
Brown & Batygin (2021) population used for ZTF, DES and the 2024 Pan-STARRS1
search through the crate's survey model (north of -30 deg, 50% complete at
r = 22.5) and shows which members only this search reaches.
Everything is from anim.json -> papers -> p9-2025-ps1-holman.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    GrowFromEdge,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, sky, widgets

CRATE = "p9-2025-ps1-holman"


def dot_key(items, font_size=17):
    row = VGroup()
    for text, col in items:
        row.add(VGroup(Dot(radius=0.07, color=col),
                       layout.label(text, font_size=font_size, color=col)).arrange(RIGHT, buff=0.1))
    return row.arrange(RIGHT, buff=0.5)


def rows(items, font_size=17, buff=0.12):
    g = VGroup(*[layout.label(t, font_size=font_size, color=c) for t, c in items])
    return g.arrange(DOWN, buff=buff, aligned_edge=LEFT)


class Ps1Holman2025(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pop = d["population"]
        pub = d["published"]
        sv = d["survey"]

        self.add(paper.scene_header(CRATE))

        # 1. what three searches had left
        m = sky.SkyMap(width=10.2, dec_range=(-75, 75), centre=(0.0, 0.8, 0.0))
        ecl, gal = m.reference_curves()
        old = [s for s in pop if s["p_before"] >= 0.5]
        new = [s for s in pop if s["p_before"] < 0.5 and s["p_after"] >= 0.5]
        left = [s for s in pop if s["p_after"] < 0.5]
        dots_old = m.dots(old, color=P.RED, radius=0.03, opacity=0.45)
        dots_new = m.dots(new, color=P.TEAL, radius=0.03)
        dots_left = m.dots(left, color=P.TEAL, radius=0.03)
        key1 = dot_key([(f"ruled out by three searches  {100 * d['before']:.0f}%", P.RED),
                        (f"not yet searched  {100 * (1 - d['before']):.0f}%", P.TEAL)])
        key1.next_to(m.frame, DOWN, buff=0.6)
        self.play(FadeIn(m), run_time=0.7)
        self.play(Create(ecl), Create(gal), run_time=0.9)
        self.play(FadeIn(dots_old, lag_ratio=0.01), FadeIn(dots_new, lag_ratio=0.01),
                  FadeIn(dots_left, lag_ratio=0.01), FadeIn(key1), run_time=1.4)
        cap = layout.say(self, "Three searches in, the teal predictions are still possible")

        # 2. the same telescope, every exposure, a magnitude deeper
        foot = m.dec_band(sv["dec_limit_deg"], 90)
        cap = layout.say(
            self, f"Pan-STARRS1 again: all {pub['exposures']:,} exposures, "
            f"down to magnitude {pub['depth_w']:.1f}", cap, hold=False)
        self.play(GrowFromEdge(foot, UP), run_time=1.6)
        self.wait(1.8)

        key2 = dot_key([(f"earlier searches  {100 * d['before']:.0f}%", P.SUBTLE),
                        (f"new with this search  +{100 * d['new']:.1f}%", P.RED),
                        (f"still viable  {100 * d['remaining']:.1f}%", P.TEAL)])
        key2.next_to(m.frame, DOWN, buff=0.6)
        cap = layout.say(self, "No planet, so the bright red ones are ruled out too", cap,
                         hold=False)
        self.play(dots_new.animate.set_color(P.RED).set_opacity(1.0),
                  dots_old.animate.set_color(P.MUTED).set_opacity(0.45),
                  FadeOut(key1), run_time=1.4)
        self.play(FadeIn(key2), run_time=0.5)
        self.wait(2.0)

        # 3. where the survivors are
        key3 = layout.label(
            f"within {d['plane_b_deg']:.0f}° of the galactic plane: "
            f"{100 * d['plane_share_of_survivors']:.0f}% of survivors, "
            f"{100 * d['plane_share_of_population']:.0f}% of all predictions",
            font_size=17, color=P.TEAL)
        key3.next_to(m.frame, DOWN, buff=0.6)
        cap = layout.say(self, "What survives sits far south or in the galactic plane", cap,
                         hold=False)
        self.play(dots_old.animate.set_opacity(0.1), dots_new.animate.set_opacity(0.12),
                  FadeOut(foot), gal.animate.set_stroke(opacity=1.0), FadeOut(key2),
                  run_time=1.4)
        self.play(FadeIn(key3), run_time=0.5)
        self.wait(2.4)

        # 4. why: depth
        r = np.array([s["r_mag"] for s in pop])
        w_old = np.array([s["p_before"] for s in pop])
        w_all = np.array([s["p_after"] for s in pop])
        edges = np.arange(17.0, 26.01, 0.5)
        h_old, _ = np.histogram(r, bins=edges, weights=w_old)
        h_all, _ = np.histogram(r, bins=edges, weights=w_all)
        tot, _ = np.histogram(r, bins=edges)
        top = max(20, int(np.ceil(tot.max() / 20.0) * 20))
        ax, labels = widgets.labeled_axes(
            [17, 26, 1], [0, top, top // 4], x_label="apparent magnitude r  (fainter →)",
            y_label="predicted planets", y_rotate=True, numbers=True, font_size=26,
            x_length=7.0, y_length=3.7, shift_down=-0.45)
        labels[1].scale(1.15)
        VGroup(ax, labels).shift(LEFT * 2.2)
        bars_old = widgets.histogram(ax, edges, h_old, color=P.MUTED, opacity=0.6)
        bars_new = widgets.histogram(ax, edges, h_all - h_old, color=P.RED, opacity=0.8,
                                     base=h_old)
        bars_left = widgets.histogram(ax, edges, tot - h_all, color=P.TEAL, opacity=0.55,
                                      base=h_all)
        depth = widgets.marker_line(ax, sv["effective_depth"], (0, top),
                                    f"half complete at r = {sv['effective_depth']:.1f}",
                                    font_size=17, side=UP)
        legend = rows([
            ("ruled out by earlier searches", P.SUBTLE),
            ("newly ruled out", P.RED),
            ("still viable", P.TEAL),
        ])
        alone = rows([
            (f"alone it would find {100 * d['alone']:.0f}%", P.FG),
            (f"(paper: {100 * pub['alone']:.0f}%)", P.FG),
        ])
        found = rows([
            ("found along the way (paper):", P.FG),
            (f"{pub['objects']} solar-system objects,", P.GREEN),
            (f"{pub['new']} of them new", P.GREEN),
        ])
        side = VGroup(legend, alone, found).arrange(DOWN, buff=0.45, aligned_edge=LEFT)
        side.move_to([4.5, 0.6, 0])
        self.play(FadeOut(VGroup(m, ecl, gal, dots_old, dots_new, dots_left, key3)),
                  FadeOut(cap), FadeIn(ax), FadeIn(labels), run_time=0.9)
        self.play(FadeIn(bars_old, lag_ratio=0.1), FadeIn(bars_left, lag_ratio=0.1),
                  FadeIn(legend), run_time=1.2)
        cap = layout.say(self, "This pass sees a magnitude fainter than the 2024 search",
                         hold=False)
        self.play(Create(depth), run_time=0.6)
        self.play(FadeIn(bars_new, lag_ratio=0.15), run_time=1.5)
        self.play(FadeIn(alone), run_time=0.5)
        self.play(FadeIn(found), run_time=0.5)
        self.wait(2.4)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Four searches rule out {100 * d['cumulative']:.0f}%. The rest is "
                  "in the galactic plane or far south.", settle=1.0)
