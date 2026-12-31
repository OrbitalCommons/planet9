"""Bucko, Soyuer & Zwick (2023): Planet9's pull in the Uranus probe's Doppler
signal, then how well the cruise localises it against the paper's Eq. (5).

Data: anim.json -> papers -> p9-2023-uranus-ranging (the range-rate signal of
the integrated cruise, one MCMC at the reference sky position, and the
five-position Fisher widths against the Allan deviation).
"""
import math

from manim import (DOWN, LEFT, RIGHT, Create, DashedVMobject, Dot, FadeIn, FadeOut,
                   Indicate, Line, Scene, VGroup)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2023-uranus-ranging"


def key_row(colour, text, dashed=False):
    if dashed:
        line = VGroup(Line(LEFT * 0.2, LEFT * 0.04, color=colour, stroke_width=3),
                      Line(RIGHT * 0.04, RIGHT * 0.2, color=colour, stroke_width=3))
    else:
        line = Line(LEFT * 0.2, RIGHT * 0.2, color=colour, stroke_width=3)
    return VGroup(line, layout.label(text, font_size=17, color=colour)).arrange(RIGHT, buff=0.15)


class UranusRanging2023(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))

        # 1. the signal: range rate with Planet9 minus without, over the cruise
        sig = d["signal"]
        top = max(abs(r["um_s"]) for r in sig)
        step = 50 if top > 100 else 20
        y_hi = step * math.ceil(top / step)
        span = d["cruise_years"]
        pl = Plot((0, span), (-y_hi, y_hi), [0, 2, 4, 6, 8], [-y_hi, 0, y_hi],
                  "years after leaving Jupiter", "change in range rate (µm/s)",
                  width=7.4, height=3.5, centre=(-1.5, 0.6))
        curve = pl.curve([r["t_yr"] for r in sig], [r["um_s"] for r in sig], P.BLUE)
        noise = d["noise_um_s"]
        scope = layout.label(
            f"{d['mass_earth']:g} Earth masses at {d['distance_au']:g} AU towards "
            f"RA {d['ra_deg']:g}°, Dec {d['dec_deg']:g}°", font_size=18,
            color=P.SUBTLE).move_to([0, 2.85, 0])
        self.play(FadeIn(pl), FadeIn(scope), run_time=1)
        cap = layout.say(self, f"Planet9 pulls on the probe throughout its {span:.0f}-year cruise to Uranus",
                         hold=False)
        self.play(Create(curve), run_time=3.5)
        self.wait(1.0)
        keys = VGroup(key_row(P.BLUE, "with Planet9 minus without"),
                      layout.label(f"daily noise: ±{noise:.1f} µm/s,", font_size=17,
                                   color=P.PURPLE),
                      layout.label("thinner than the line", font_size=17, color=P.PURPLE),
                      ).arrange(DOWN, buff=0.15, aligned_edge=LEFT).move_to([4.7, 1.9, 0])
        box = paper.result_readout("probe displaced at Uranus",
                                   f"{d['end_displacement_km']:.0f} km", P.BLUE)
        box.move_to([4.7, 0.2, 0])
        pub = layout.label(f"paper: about {d['published_displacement_km']:g} km",
                           font_size=18, color=P.SUBTLE).next_to(box, DOWN, buff=0.2)
        self.play(FadeIn(keys), FadeIn(box), FadeIn(pub), run_time=1)
        cap = layout.say(self, "The pull stands far above the noise, so daily tracking can see it", cap)
        self.play(Indicate(curve, color=P.BLUE, scale_factor=1.0), run_time=1.2)

        # 2. localisation width against the radio link's Allan deviation
        rows = d["by_noise"]
        xs = [r["sigma_rel"] for r in rows]
        keys_w = ("ra_deg", "dec_deg", "published_ra_deg", "published_dec_deg")
        lowest = min(r[k] for r in rows for k in keys_w)
        y_lo = 10 ** math.floor(math.log10(lowest))
        y_ticks = [v for v in (0.001, 0.01, 0.1, 1.0) if v >= y_lo]
        wp = Plot((min(xs) * 0.8, 1.25), (y_lo, 2.0), xs, y_ticks,
                  "Allan deviation relative to Cassini's", "localisation width (degrees)",
                  x_log=True, y_log=True, x_fmt=lambda v: f"{v:.2g}", y_fmt=lambda v: f"{v:g}",
                  width=7.4, height=3.5, centre=(-1.5, 0.6))

        def line(key, colour, dashed=False):
            c = wp.curve(xs, [r[key] for r in rows], colour)
            return DashedVMobject(c[0], num_dashes=28) if dashed else c

        ours = VGroup(line("ra_deg", P.TEAL), line("dec_deg", P.GREEN))
        dots = VGroup(*[Dot(wp.p(x, r[k]), radius=0.05, color=c) for x, r in zip(xs, rows)
                        for k, c in (("ra_deg", P.TEAL), ("dec_deg", P.GREEN))])
        theirs = VGroup(line("published_ra_deg", P.TEAL, True),
                        line("published_dec_deg", P.GREEN, True))
        keys2 = VGroup(key_row(P.TEAL, "right ascension, ours"),
                       key_row(P.GREEN, "declination, ours"),
                       key_row(P.SUBTLE, "dashed: paper's Eq. 5", dashed=True)
                       ).arrange(DOWN, buff=0.2, aligned_edge=LEFT).move_to([4.6, 1.9, 0])
        self.play(FadeOut(VGroup(pl, curve, keys, box, pub)), FadeIn(wp), run_time=1)
        cap = layout.say(self, "Fit the signal for the planet's direction, then improve the radio link", cap,
                         hold=False)
        self.play(Create(ours), FadeIn(dots), FadeIn(keys2), run_time=2.5)
        self.wait(1.0)
        self.play(Create(theirs), run_time=1.5)
        slope = VGroup(
            layout.label(f"slope, ours: {d['b1_ra']:.2f} and {d['b1_dec']:.2f}",
                         font_size=17, color=P.FG),
            layout.label(f"paper: {d['published_b1_ra']:.2f} and {d['published_b1_dec']:.2f}",
                         font_size=17, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).next_to(keys2, DOWN, buff=0.35,
                                                               aligned_edge=LEFT)
        cap = layout.say(self, f"Our widths sit about {d['ra_ratio']:.0f} times above the paper's and shrink only linearly", cap)
        self.play(FadeIn(slope), run_time=0.8)
        self.wait(1.2)

        # 3. the paper's method at the reference position
        box2 = paper.result_readout("MCMC width, right ascension",
                                    f"{d['mcmc_ra_deg']:.2f}°", P.TEAL)
        box2.move_to([4.7, -0.75, 0])
        pub2 = layout.label(f"paper: {d['published_ra_deg']:.2f}°, {d['ra_ratio']:.1f} times narrower",
                            font_size=17, color=P.SUBTLE).next_to(box2, DOWN, buff=0.15)
        cap = layout.say(self, "A full posterior sample at the central sky position agrees with the forecast", cap)
        self.play(FadeIn(box2), FadeIn(pub2), run_time=1)
        self.play(Indicate(box2, scale_factor=1.04), run_time=1)
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(
            self, f"Planet9 localised to {d['mcmc_ra_deg']:.2f}° by {d['mcmc_dec_deg']:.2f}°; "
            f"paper: {d['published_ra_deg']:.2f}° by {d['published_dec_deg']:.2f}°.", settle=1)
