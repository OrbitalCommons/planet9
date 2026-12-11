"""Meisner et al. (2016) -- searching for Planet Nine with coadded WISE and
NEOWISE-Reactivation images.

Single WISE exposures reach W1 = 15.3; coadding the dozen exposures of a day
reaches 16.66, which for the most luminous model atmosphere of Fortney et al.
(2016) moves the reach from 430 to 800 AU. The search covered the patch of sky
that the Cassini ranging analysis favoured and found nothing. Reproduced in
p9-2016-wise-coadd: depths, brightness curves and reaches are the crate's own
(anim.json -> papers -> p9-2016-wise-coadd).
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
from p9_manim import dataio, layout, paper, sky

CRATE = "p9-2016-wise-coadd"


class WiseCoadd2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        region = d["region"]

        self.add(paper.scene_header(CRATE))

        # 1. where they looked
        m = sky.SkyMap(width=10.4, dec_range=(-75, 75), centre=(0.0, 0.5, 0.0))
        ecl, gal = m.reference_curves()
        patch = m.box(region["ra_lo"], region["ra_hi"], region["dec_lo"], region["dec_hi"],
                      opacity=0.3)
        patch_lab = layout.label(
            f"searched: {region['area_deg2']:,.0f} deg²\n"
            f"(paper: {region['published_area_deg2']:,.0f})", font_size=17, color=P.PURPLE,
            line_spacing=0.9)
        patch_lab.next_to(patch, DOWN, buff=0.12).align_to(patch, RIGHT)
        key = m.legend([("ecliptic", P.ORANGE), ("galactic plane ±10°", P.PURPLE)])
        self.play(FadeIn(m), run_time=0.6)
        self.play(Create(ecl), Create(gal), FadeIn(key), run_time=1.0)
        self.play(FadeIn(patch, scale=1.6), FadeIn(patch_lab), run_time=0.8)
        cap = layout.say(self, "They searched the patch of sky that Cassini ranging favoured")
        self.play(FadeOut(VGroup(m, ecl, gal, key, patch, patch_lab, cap)), run_time=0.4)

        # 2. how stacking deepens the search
        dv = d["depth_vs_frames"]
        frames = np.array(dv["frames"], dtype=float)
        depths = np.array(dv["w1_depth"])
        per_decade = float(np.interp(10.0, frames, depths) - depths[0])
        plot = Plot([0, 40], [15.0, 17.5], [1, 10, 20, 30, 40], [15.0, 15.5, 16.0, 16.5, 17.0, 17.5],
                    "exposures coadded", "limiting W1 magnitude (deeper upward)",
                    y_fmt="{:.1f}")
        curve = plot.curve(frames, depths, P.PURPLE)
        single = Dot(plot.p(1, d["single_depth"]), radius=0.07, color=P.PURPLE)
        single_lab = layout.label(f"one exposure: W1 = {d['single_depth']:.1f}", font_size=17,
                                  color=P.PURPLE)
        single_lab.next_to(single, RIGHT, buff=0.25).shift(DOWN * 0.12)
        self.play(FadeIn(plot), FadeIn(single), FadeIn(single_lab), run_time=0.6)
        self.play(Create(curve), run_time=1.4)
        cap = layout.say(
            self, f"Ten times the exposures reaches {per_decade:.2f} magnitudes fainter")

        target = plot.hline(d["published_coadd_depth"], P.FG)
        target_lab = layout.label(
            f"paper: {d['published_completeness'] * 100:.0f}% complete to "
            f"W1 = {d['published_coadd_depth']:.2f}", font_size=17,
            color=P.FG)
        target_lab.next_to(target.get_end(), UP, buff=0.1).align_to(target.get_end(), RIGHT)
        n = ValueTracker(1.0)
        day = always_redraw(lambda: Dot(
            plot.p(n.get_value(), np.interp(n.get_value(), frames, depths)), radius=0.08,
            color=P.GREEN))
        self.play(Create(target), FadeIn(target_lab), FadeIn(day), run_time=0.6)
        self.play(n.animate.set_value(d["frames_per_coadd"]), run_time=1.6)
        day_lab = layout.label(f"{d['frames_per_coadd']:.0f} exposures", font_size=17,
                               color=P.GREEN)
        day_lab.next_to(day, DOWN, buff=0.18).shift(RIGHT * 0.7)
        self.play(FadeIn(day_lab), run_time=0.3)
        cap = layout.say(
            self, f"One day of WISE passes, about {d['frames_per_coadd']:.0f} exposures, "
            "reaches that depth", cap)
        self.play(FadeOut(VGroup(plot, curve, single, single_lab, target, target_lab, day,
                                 day_lab, cap)), run_time=0.4)

        # 3. how far that reaches
        dist = np.array(d["distance_au"])
        refl = d["w1_reflected"]
        w1_lum = np.array(d["w1_luminous"])
        w1_sun = np.array(refl["default"])
        plot2 = Plot([100, 1000], [21.0, 12.0], [200, 400, 600, 800, 1000],
                     [20, 18, 16, 14, 12], "distance from the Sun (AU)",
                     "W1 magnitude (brighter upward)")
        lum = plot2.curve(dist, w1_lum, P.BLUE)
        sun = plot2.curve(dist, w1_sun, P.SUN)
        lum_lab = layout.label("brightest model atmosphere", font_size=17, color=P.BLUE)
        lum_lab.next_to(plot2.p(300, np.interp(300, dist, w1_lum)), UP, buff=0.3)
        lum_lab.shift(RIGHT * 1.3)
        sun_lab = layout.label(
            f"reflected sunlight only (albedo {refl['albedo_default']:.2f})", font_size=17,
            color=P.SUN)
        sun_lab.next_to(plot2.p(600, 19.6), RIGHT, buff=0.0)
        self.play(FadeIn(plot2), run_time=0.5)
        self.play(Create(lum), Create(sun), FadeIn(lum_lab), FadeIn(sun_lab), run_time=1.5)
        cap = layout.say(
            self, f"How bright a {d['mass_earth']:.0f} Earth-mass planet looks depends on "
            "its atmosphere")

        # the survey limit slides from single exposures down to the coadd depth,
        # and the distance it reaches slides out along each computed curve
        depth = ValueTracker(d["single_depth"])

        def limit_label(text):
            lab = layout.label(text, font_size=17, color=P.PURPLE)
            lab.next_to(plot2.p(1000, depth.get_value()), UP, buff=0.1)
            return lab.align_to(plot2.p(1000, 0), RIGHT)

        def reach_dot(mags):
            return Dot(plot2.p(np.interp(depth.get_value(), mags, dist), depth.get_value()),
                       radius=0.07, color=P.GREEN)

        def reach_label(key, corner):
            lab = layout.label(f"{d[key]:.0f} AU", font_size=17, color=P.GREEN)
            return lab.next_to(plot2.p(d[key], depth.get_value()), corner, buff=0.08)

        single_line = plot2.hline(depth.get_value(), P.PURPLE)
        before = VGroup(limit_label("single exposures"), reach_dot(w1_lum), reach_dot(w1_sun),
                        reach_label("reach_luminous_single_au", DOWN + LEFT),
                        reach_label("reach_reflected_single_au", UP + RIGHT))
        self.play(Create(single_line), FadeIn(before), run_time=0.8)
        self.wait(0.6)
        limit = always_redraw(lambda: plot2.hline(depth.get_value(), P.PURPLE))
        dots = VGroup(always_redraw(lambda: reach_dot(w1_lum)),
                      always_redraw(lambda: reach_dot(w1_sun)))
        self.add(limit, dots)
        self.play(depth.animate.set_value(d["coadd_depth"]), run_time=2.0)
        after = VGroup(limit_label("coadds"),
                       reach_label("reach_luminous_coadd_au", DOWN + LEFT),
                       reach_label("reach_reflected_coadd_au", UP + RIGHT))
        self.play(FadeIn(after), run_time=0.4)
        cap = layout.say(
            self, f"Coadds push the reach from {d['reach_luminous_single_au']:.0f} to "
            f"{d['reach_luminous_coadd_au']:.0f} AU (paper: "
            f"{d['published_single_reach_au']:.0f} to {d['published_coadd_reach_au']:.0f})",
            cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"The bright model is detectable to {d['reach_luminous_coadd_au']:.0f} AU "
            f"at the paper's {100 * d['published_completeness']:.0f}% completeness.", settle=1.0)
