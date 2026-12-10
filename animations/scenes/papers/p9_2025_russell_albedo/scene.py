"""Russell & White (2025) -- the radius, composition, albedo and absolute
magnitude of Planet Nine.

From cold exoplanets of measured mass and radius the paper argues a 6.6
Earth-mass Planet Nine is a mini-Neptune: 2.0-2.6 Earth radii, a thin
hydrogen-helium envelope, albedo 0.33-0.47. The crate folds those endpoints
through the reflected-light law (p9-core photometry) to get the absolute and
apparent magnitudes. Everything is from anim.json -> papers ->
p9-2025-russell-albedo.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Circle,
    Create,
    DashedVMobject,
    FadeIn,
    FadeOut,
    GrowFromCenter,
    Line,
    Polygon,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2025-russell-albedo"


def rows(items, font_size=17, buff=0.1, align=LEFT):
    g = VGroup(*[layout.label(t, font_size=font_size, color=c) for t, c in items])
    return g.arrange(DOWN, buff=buff, aligned_edge=align)


def globe(radius_earth, albedo, scale, color, title, lines, baseline):
    """A disc drawn to scale, brightness following the albedo, with its facts."""
    disc = Circle(radius=radius_earth * scale, color=color, stroke_width=2)
    disc.set_fill(color, opacity=0.15 + 1.2 * albedo)
    head = layout.label(title, font_size=18, color=color, weight="BOLD")
    body = VGroup(*[layout.label(t, font_size=17, color=P.FG) for t in lines])
    body.arrange(DOWN, buff=0.1)
    text = VGroup(head, body).arrange(DOWN, buff=0.14)
    disc.move_to([0, baseline + radius_earth * scale, 0])
    text.move_to([0, baseline - 0.25 - text.height / 2, 0])
    return VGroup(disc, text)


class RussellAlbedo2025(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pub = d["published"]
        faint, bright, nep = d["faint"], d["bright"], d["scaled_neptune"]
        r_star = d["most_likely_distance_au"]

        self.add(paper.scene_header(CRATE))

        # 1. what a 6.6 Earth-mass planet is made of, to scale
        scale = 0.42
        base = -0.1
        earth = globe(1.0, 0.3, scale, P.SUBTLE, "Earth", ["for scale"], base)
        small = globe(faint["radius_earth"], faint["albedo"], scale, P.BLUE, "thin envelope",
                      [f"{faint['radius_earth']:.1f} Earth radii",
                       f"{100 * faint['envelope_fraction']:.1f}% hydrogen and helium",
                       f"reflects {100 * faint['albedo']:.0f}%"], base)
        large = globe(bright["radius_earth"], bright["albedo"], scale, P.BLUE,
                      "thick envelope",
                      [f"{bright['radius_earth']:.1f} Earth radii",
                       f"{100 * bright['envelope_fraction']:.1f}% hydrogen and helium",
                       f"reflects {100 * bright['albedo']:.0f}%"], base)
        old = globe(nep["radius_earth"], nep["albedo"], scale, P.PURPLE,
                    "scaled-down Neptune",
                    [f"{nep['radius_earth']:.1f} Earth radii", "what searches assumed",
                     f"reflects {100 * nep['albedo']:.0f}%"], base)
        for g, x in ((earth, -5.6), (small, -2.5), (large, 1.1), (old, 4.8)):
            g.shift(RIGHT * x)
        self.play(GrowFromCenter(earth[0]), FadeIn(earth[1]), run_time=0.7)
        cap = layout.say(
            self, f"Known cold planets of {pub['mass_earth']:.1f} Earth masses are "
            "mini-Neptunes", hold=False)
        self.play(GrowFromCenter(small[0]), FadeIn(small[1]), run_time=0.9)
        self.play(GrowFromCenter(large[0]), FadeIn(large[1]), run_time=0.9)
        self.wait(1.8)
        cap = layout.say(self, "Searches had assumed a bigger, scaled-down Neptune", cap,
                         hold=False)
        self.play(GrowFromCenter(old[0]), FadeIn(old[1]), run_time=1.0)
        self.wait(2.0)

        # 2. how bright that makes it
        dist = np.array(d["distance_au"])
        x_lo, x_hi = 300, 1000
        pl = Plot([x_lo, x_hi], [18, 25], [300, 500, 700, 900], [18, 20, 22, 24],
                  "distance from the Sun (AU)", "apparent magnitude V  (fainter ↑)", width=6.8,
                  height=4.2, centre=(-1.9, 0.5))
        band = Polygon(
            *[pl.p(x, y) for x, y in zip(dist, faint["v_curve"])],
            *[pl.p(x, y) for x, y in zip(dist[::-1], bright["v_curve"][::-1])],
            stroke_width=0).set_fill(P.BLUE, opacity=0.3)
        c_faint = pl.curve(dist, faint["v_curve"], P.BLUE, stroke_width=2.5)
        c_bright = pl.curve(dist, bright["v_curve"], P.BLUE, stroke_width=2.5)
        c_old = VGroup(*[DashedVMobject(seg, num_dashes=40)
                         for seg in pl.curve(dist, nep["v_curve"], P.PURPLE, stroke_width=2.5)])
        ps1 = VGroup(pl.hline(d["depths"]["ps1"], P.FG, stroke_width=2),
                     layout.label(f"Pan-STARRS1 sees to {d['depths']['ps1']:.1f}", font_size=17,
                                  color=P.FG))
        ps1[1].next_to(pl.p(x_hi, d["depths"]["ps1"]), DOWN, buff=0.1).align_to(
            pl.p(x_hi, 18), RIGHT)
        des = VGroup(pl.hline(d["depths"]["des"], P.FG, stroke_width=2),
                     layout.label(f"DES sees to {d['depths']['des']:.1f}", font_size=17,
                                  color=P.FG))
        des[1].next_to(pl.p(x_lo, d["depths"]["des"]), UP, buff=0.1).align_to(
            pl.p(x_lo, 18), LEFT).shift(RIGHT * 0.15)
        key_old = VGroup(Line(LEFT * 0.2, RIGHT * 0.2, color=P.PURPLE, stroke_width=3),
                         layout.label("scaled-down Neptune", font_size=17, color=P.PURPLE)
                         ).arrange(RIGHT, buff=0.14)
        key_new = VGroup(Line(LEFT * 0.2, RIGHT * 0.2, color=P.BLUE, stroke_width=6)
                         .set_opacity(0.6),
                         layout.label("mini-Neptune, thick to thin", font_size=17, color=P.BLUE)
                         ).arrange(RIGHT, buff=0.14)
        key = VGroup(key_old, key_new).arrange(DOWN, buff=0.14, aligned_edge=LEFT)
        facts_h = rows([
            ("absolute magnitude H", P.FG),
            (f"{d['h_bright']:.1f} to {d['h_faint']:.1f}", P.TEAL),
            (f"paper: {pub['h'][0]:.1f} to {pub['h'][1]:.1f}", P.FG),
        ])
        facts_v = rows([
            (f"at {r_star:.0f} AU", P.FG),
            (f"V = {d['v_bright']:.1f} to {d['v_faint']:.1f}", P.TEAL),
            (f"paper: {pub['v'][0]:.1f} to {pub['v'][1]:.1f}", P.FG),
            ("(distance fitted here to", P.SUBTLE),
            ("the paper's magnitudes)", P.SUBTLE),
        ])
        side = VGroup(key, facts_h, facts_v).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        side.move_to([4.5, 0.6, 0])
        self.play(FadeOut(VGroup(earth, small, large, old)), FadeOut(cap), FadeIn(pl),
                  run_time=0.9)
        self.play(Create(c_old), FadeIn(key_old), run_time=1.2)
        cap = layout.say(self, "Reflected sunlight fades steeply with distance", hold=False)
        self.play(Create(ps1[0]), FadeIn(ps1[1]), Create(des[0]), FadeIn(des[1]), run_time=0.9)
        self.wait(1.2)
        cap = layout.say(self, "A mini-Neptune is as faint as that, or fainter", cap,
                         hold=False)
        self.play(FadeIn(band), Create(c_faint), Create(c_bright), FadeIn(key_new),
                  run_time=1.4)
        self.play(FadeIn(facts_h), run_time=0.5)
        self.wait(1.4)

        here = pl.vline(r_star, P.FG, stroke_width=2)
        span = Line(pl.p(r_star, d["v_bright"]), pl.p(r_star, d["v_faint"]), color=P.TEAL,
                    stroke_width=7)
        cap = layout.say(
            self, f"At {r_star:.0f} AU it would be too faint for Pan-STARRS1", cap, hold=False)
        self.play(Create(here), run_time=0.7)
        self.play(Create(span), FadeIn(facts_v), run_time=0.8)
        self.wait(2.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "A mini-Neptune Planet Nine is smaller than assumed and shines near "
                  f"V = {0.5 * (d['v_bright'] + d['v_faint']):.0f}.", settle=1.0)
