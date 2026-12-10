"""Cowan, Holder & Kaib (2016) -- the case for finding Planet Nine with CMB
experiments.

A Neptune-sized body at 40 K shines by reflected sunlight only in the optical
and near-infrared; beyond about 16 µm its own heat takes over, peaking (per
unit frequency) near 127 µm and still delivering several mJy at 1-3 mm, where
cosmology experiments
map large areas of sky again and again. Reproduced in p9-2016-cowan-thermal;
the spectrum and the flux-distance curves are the crate's own
(anim.json -> papers -> p9-2016-cowan-thermal).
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
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper

CRATE = "p9-2016-cowan-thermal"


def exponent(value):
    """The power of ten of a log-axis tick, as a plain number."""
    return f"{np.log10(value):.0f}"


class CowanThermal2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        sed = d["sed"]
        lam = 10 ** np.array(sed["log_wavelength_um"])
        refl = 10 ** np.array(sed["log_reflected_mjy"])
        therm = 10 ** np.array(sed["log_thermal_mjy"])

        self.add(paper.scene_header(CRATE))

        # 1. the spectrum: reflected sunlight, then the planet's own heat
        plot = Plot([0.3, 1e4], [1e-8, 1e3], [1, 10, 100, 1000, 10000],
                    [1e-8, 1e-6, 1e-4, 1e-2, 1, 100], "wavelength (µm)",
                    "flux density (mJy), power of ten", x_log=True, y_log=True, y_fmt=exponent)
        self.play(FadeIn(plot), run_time=0.6)

        c_refl = plot.curve(lam, refl, P.SUN)
        c_therm = plot.curve(lam, therm, P.BLUE)
        key = VGroup(
            layout.label("reflected sunlight", font_size=18, color=P.SUN),
            layout.label(f"its own heat, {d['temp_k']:.0f} K", font_size=18, color=P.BLUE),
        ).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
        key.move_to(plot.p(2.4, 60.0))

        self.play(Create(c_refl), FadeIn(key[0]), run_time=1.4)
        cap = layout.say(
            self, f"In visible light a planet at {d['distance_au']:.0f} AU reflects the Sun.")

        cross = plot.vline(d["crossover_um"], P.FG, y_to=1.0)
        cross_lab = layout.label(f"heat wins beyond {d['crossover_um']:.0f} µm", font_size=18,
                                 color=P.FG)
        cross_lab.next_to(plot.p(d["crossover_um"], 1e-7), RIGHT, buff=0.15)
        peak = Dot(plot.p(d["wien_peak_um"], np.interp(d["wien_peak_um"], lam, therm)),
                   radius=0.06, color=P.BLUE)
        self.play(Create(c_therm), FadeIn(key[1]), run_time=1.6)
        self.play(Create(cross), FadeIn(cross_lab), FadeIn(peak), run_time=0.7)
        cap = layout.say(
            self, f"Its own heat peaks near {d['wien_peak_um']:.0f} µm in flux per frequency.", cap)

        bands = d["cmb_bands"]
        waves = [b["wavelength_um"] for b in bands]
        window = plot.band(min(waves) / 1.25, max(waves) * 1.25, 1e-8, 1e3, P.PURPLE,
                           opacity=0.18)
        win_lab = layout.label("CMB surveys", font_size=18, color=P.PURPLE)
        win_lab.next_to(window, UP, buff=0.08)
        band_dots = VGroup(*[
            Dot(plot.p(b["wavelength_um"], b["flux_mjy"]), radius=0.06, color=P.PURPLE)
            for b in bands])
        f_lo = min(b["flux_mjy"] for b in bands)
        f_hi = max(b["flux_mjy"] for b in bands)
        self.play(FadeIn(window), FadeIn(win_lab), run_time=0.6)
        self.play(FadeIn(band_dots, lag_ratio=0.4), run_time=0.9)
        cap = layout.say(
            self, f"CMB telescopes scan at {min(waves) / 1000:.0f}-{max(waves) / 1000:.0f} mm, "
            f"where it gives {f_lo:.0f}-{f_hi:.0f} mJy.", cap)
        self.play(FadeOut(VGroup(plot, c_refl, c_therm, key, cross, cross_lab, peak, window,
                                 win_lab, band_dots, cap)), run_time=0.4)

        # 2. how bright at 1 mm, and how far out
        fd = d["flux_vs_distance"]
        dist = np.array(fd["distance_au"])
        fid_mjy = np.array(fd["fiducial_mjy"])
        plot2 = Plot([200, 1400], [0.5, 300], [200, 400, 600, 800, 1000, 1200, 1400],
                     [1, 3, 10, 30, 100], "distance from the Sun (AU)",
                     "flux density at 1 mm (mJy)", y_log=True)
        fid = plot2.curve(dist, fid_mjy, P.BLUE)
        faint = plot2.curve(dist, fd["faint_mjy"], P.TEAL)
        fid_lab = layout.label(
            f"{d['mass_earth']:.0f} M⊕ at {d['temp_k']:.0f} K", font_size=18, color=P.BLUE)
        fid_lab.next_to(plot2.p(dist[48], fid_mjy[48]), UP, buff=0.25)
        faint_lab = layout.label(
            f"{fd['faint_mass_earth']:.0f} M⊕ at {fd['faint_temp_k']:.0f} K", font_size=18,
            color=P.TEAL)
        faint_lab.next_to(plot2.p(dist[20], fd["faint_mjy"][20]), DOWN, buff=0.3)
        self.play(FadeIn(plot2), run_time=0.5)
        self.play(Create(fid), Create(faint), FadeIn(fid_lab), FadeIn(faint_lab), run_time=1.4)
        cap = layout.say(self, "At a millimetre the glow fades as distance squared.")

        # slide a marker out along the computed curve to the paper's distance
        where = ValueTracker(float(dist[0]))
        here = always_redraw(lambda: Dot(
            plot2.p(where.get_value(), np.interp(where.get_value(), dist, fid_mjy)),
            radius=0.08, color=P.GREEN))
        pub = plot2.hline(d["published_flux_1mm_mjy"], P.FG)
        pub_lab = layout.label(
            f"paper: {d['published_flux_1mm_mjy']:.0f} mJy at {d['distance_au']:.0f} AU",
            font_size=18, color=P.FG)
        pub_lab.next_to(pub.get_end(), UP, buff=0.1).align_to(pub.get_end(), RIGHT)
        self.play(FadeIn(here), Create(pub), FadeIn(pub_lab), run_time=0.6)
        self.play(where.animate.set_value(d["distance_au"]), run_time=1.8)
        here_lab = layout.label(f"reproduced: {d['flux_1mm_mjy']:.0f} mJy", font_size=18,
                                color=P.GREEN)
        drop = plot2.vline(d["distance_au"], P.GREEN, y_from=d["flux_1mm_mjy"],
                           y_to=d["published_flux_1mm_mjy"])
        here_lab.next_to(drop, RIGHT, buff=0.15)
        self.play(Create(drop), FadeIn(here_lab), run_time=0.6)
        cap = layout.say(
            self, f"The blackbody model gives {d['flux_1mm_mjy']:.0f} mJy; the paper quotes "
            f"{d['published_flux_1mm_mjy']:.0f}.", cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Planet Nine glows at a millimetre, where CMB surveys already scan.",
            settle=1.0)
