"""Fortney et al. (2016) -- atmosphere, spectra, evolution and detectability.

Interior models leave Planet Nine at no more than 35-50 K, held there by its
own heat rather than by sunlight. At that temperature methane condenses, and
the clear hydrogen atmosphere lets 3-5 µm light escape some twenty orders of
magnitude above what a blackbody of the same temperature emits. Illustrated by
p9-2016-fortney-thermal, whose energy balance (with the heat flow calibrated to
the paper's models, so not a reproduction) gives the temperatures and the
blackbody spectrum shown here
(anim.json -> papers -> p9-2016-fortney-thermal).
"""
import numpy as np
from manim import (
    DOWN,
    RIGHT,
    UP,
    Arrow,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    GrowArrow,
    Line,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper

CRATE = "p9-2016-fortney-thermal"


def exponent(value):
    """The power of ten of a log-axis tick, as a plain number."""
    return f"{np.log10(value):.0f}"


class FortneyThermal2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pub = d["published"]

        self.add(paper.scene_header(CRATE))

        # 1. how warm: internal heat against sunlight
        tv = d["temp_vs_distance"]
        plot = Plot([0, 1000], [0, 60], [0, 200, 400, 600, 800, 1000], [0, 10, 20, 30, 40, 50, 60],
                    "distance from the Sun (AU)", "temperature (K)", width=9.0,
                    centre=(-0.9, 0.55))
        band = plot.band(0, 1000, pub["teff_min_k"], pub["teff_max_k"], P.FG, opacity=0.10)
        band_lab = layout.label(
            f"paper: at most\n{pub['teff_min_k']:.0f}-{pub['teff_max_k']:.0f} K for\n"
            f"{pub['mass_min_earth']:.0f}-{pub['mass_max_earth']:.0f} M⊕",
            font_size=17, color=P.FG, line_spacing=0.9)
        band_lab.next_to(band, RIGHT, buff=0.25)
        sun = plot.curve(tv["distance_au"], tv["solar_only_k"], P.SUN)
        sun_lab = layout.label("heated by sunlight alone", font_size=17, color=P.SUN)
        sun_lab.next_to(plot.p(560, d["t_solar_10me"]), UP, buff=0.3)
        self.play(FadeIn(plot), run_time=0.6)
        self.play(Create(sun), FadeIn(sun_lab), run_time=1.3)
        cap = layout.say(
            self, f"Sunlight alone would leave Planet9 at {d['t_solar_10me']:.0f} K "
            f"at {d['distance_au']:.0f} AU")

        own = plot.curve(tv["distance_au"], tv["with_internal_heat_k"], P.BLUE)
        own_lab = layout.label(f"{d['mass_10me_earth']:.0f} M⊕ with its own heat: "
                               f"{d['teff_10me']:.0f} K", font_size=17,
                               color=P.BLUE)
        own_lab.next_to(plot.p(790, pub["teff_min_k"]), DOWN, buff=0.18)
        self.play(Create(own), run_time=1.4)
        self.play(FadeIn(own_lab), run_time=0.4)
        cap = layout.say(
            self, f"Heat left from its formation holds it at {d['teff_10me']:.0f} K instead "
                  "(heat flow scaled to the paper)",
            cap)

        # lighter and heavier planets, labelled outside the paper's band
        others = VGroup()
        for key, mass, edge, side in (("teff_5me", pub["mass_min_earth"], "teff_min_k", DOWN),
                                      ("teff_20me", pub["mass_max_earth"], "teff_max_k", UP)):
            dot = Dot(plot.p(d["distance_au"], d[key]), radius=0.06, color=P.BLUE)
            lab = layout.label(f"{mass:.0f} M⊕: {d[key]:.0f} K", font_size=17, color=P.BLUE)
            lab.next_to(plot.p(d["distance_au"] - 190, pub[edge]), side, buff=0.18)
            tie = Line(dot.get_center(), lab.get_right() + RIGHT * 0.1, color=P.BLUE,
                       stroke_width=1.2)
            others.add(VGroup(tie, dot, lab))
        self.play(FadeIn(band), FadeIn(band_lab), run_time=0.6)
        self.play(FadeIn(others, lag_ratio=0.5), run_time=1.0)
        cap = layout.say(
            self, f"That is {d['internal_to_solar']:.0f} times the sunlight it absorbs", cap)
        self.play(FadeOut(VGroup(plot, band, band_lab, sun, sun_lab, own, own_lab, others, cap)),
                  run_time=0.4)

        # 2. the spectrum of a body that cold
        sed = d["sed"]
        lam = 10 ** np.array(sed["log_wavelength_um"])
        flux = 10 ** np.array(sed["log_flux_jy"])
        plot2 = Plot([1, 3000], [1e-45, 1e3], [1, 10, 100, 1000],
                     [1e-40, 1e-30, 1e-20, 1e-10, 1], "wavelength (µm)",
                     "flux density (Jy), power of ten", x_log=True, y_log=True, y_fmt=exponent)
        body = plot2.curve(lam, flux, P.BLUE)
        body_lab = layout.label(f"blackbody at {d['teff_10me']:.0f} K", font_size=17,
                                color=P.BLUE)
        body_lab.next_to(plot2.p(d["sed_peak_um"], d["far_ir_flux_jy"]), DOWN, buff=0.35)
        self.play(FadeIn(plot2), run_time=0.5)
        self.play(Create(body), FadeIn(body_lab), run_time=1.5)
        cap = layout.say(
            self, f"A {d['teff_10me']:.0f} K blackbody peaks near {d['sed_peak_um']:.0f} µm "
            "and vanishes at short wavelengths")

        w1, w2 = d["w1"], d["w2"]
        wise = VGroup(*[
            Dot(plot2.p(w["wavelength_um"], 10 ** w["log_flux_jy"]), radius=0.06, color=P.PURPLE)
            for w in (w1, w2)])
        window = plot2.band(w1["wavelength_um"] / 1.12, w2["wavelength_um"] * 1.12, 1e-45, 1e3,
                            P.PURPLE, opacity=0.16)
        win_lab = layout.label("WISE W1, W2", font_size=17, color=P.PURPLE)
        win_lab.next_to(window, UP, buff=0.08)
        self.play(FadeIn(window), FadeIn(win_lab), FadeIn(wise), run_time=0.8)

        lift = pub["near_ir_excess_dex"]
        start = plot2.p(w2["wavelength_um"], 10 ** w2["log_flux_jy"])
        end = plot2.p(w2["wavelength_um"], 10 ** (w2["log_flux_jy"] + lift))
        arrow = Arrow(start, end, color=P.TEAL, buff=0.08, stroke_width=4,
                      max_tip_length_to_length_ratio=0.12)
        lift_lab = layout.label(
            f"paper: model atmospheres are\n~{lift:.0f} powers of ten brighter here",
            font_size=17, color=P.TEAL, line_spacing=0.9)
        lift_lab.move_to(plot2.p(200, 1e-28))
        self.play(GrowArrow(arrow), run_time=1.2)
        self.play(FadeIn(lift_lab), run_time=0.5)
        cap = layout.say(
            self, "With its methane frozen out, the real atmosphere leaks light there", cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Cold but not dark: a methane-poor Planet9 could just show up in WISE.",
            settle=1.0)
