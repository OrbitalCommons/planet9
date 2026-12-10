"""Belyakov, Bernardinelli & Brown (2022) -- limits on the detection of Planet
Nine in the Dark Energy Survey.

DES imaged 5,000 deg² of the southern sky ten times over six years to r = 23.8,
far deeper than ZTF, with different bands and completeness definitions. Nearly every predicted
Planet Nine -- but only the few whose paths cross its footprint can be tested.
Reproduced in p9-2022-des: the footprint, the population scored by both the
DES and ZTF survey models, the recovery rates and the exclusion bookkeeping
are the crate's own (anim.json -> papers -> p9-2022-des).
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    FadeIn,
    FadeOut,
    LaggedStart,
    Polygon,
    Scene,
    Square,
    SurroundingRectangle,
    VGroup,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper, sky

CRATE = "p9-2022-des"


def _readout(title, value, note, colour):
    """A boxed number with a readable title and comparison."""
    rows = [layout.label(title, font_size=17, color=P.FG),
            layout.label(value, font_size=28, color=colour, weight="BOLD"),
            layout.label(note, font_size=16, color=P.SUBTLE)]
    g = VGroup(*rows).arrange(DOWN, buff=0.1)
    box = SurroundingRectangle(g, color=colour, buff=0.18, corner_radius=0.08)
    box.set_fill(colour, opacity=0.06)
    return VGroup(box, g)


def _bars(plot, edges, counts, base, colour, opacity):
    g = VGroup()
    for k, n in enumerate(counts):
        if n <= 0:
            continue
        a = plot.p(edges[k], base[k])
        b = plot.p(edges[k + 1], base[k] + n)
        bar = Polygon(a, [b[0], a[1], 0], b, [a[0], b[1], 0], color=colour, stroke_width=0.6)
        g.add(bar.set_fill(colour, opacity=opacity))
    return g


def _key_row(text, colour, opacity):
    swatch = Square(side_length=0.22, color=colour, stroke_width=0.8)
    swatch.set_fill(colour, opacity=opacity)
    return VGroup(swatch, layout.label(text, font_size=17, color=P.FG)).arrange(RIGHT, buff=0.14)


class Des2022(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pop = d["population"]
        ztf = [s for s in pop if s["p_ztf"] >= 0.5]
        new = [s for s in pop if s["p_ztf"] < 0.5 and s["p_des"] >= 0.5]
        rest = [s for s in pop if s["p_ztf"] < 0.5 and s["p_des"] < 0.5]
        self.add(paper.scene_header(CRATE))

        # 1. the predicted planets, and what ZTF already removed
        m = sky.SkyMap(width=9.4, dec_range=(-80, 80), centre=(-1.6, 0.55, 0.0), ra_centre=0.0)
        ecl, gal = m.reference_curves()
        dz = m.dots(ztf, color=P.TEAL, radius=0.028)
        dn = m.dots(new, color=P.TEAL, radius=0.028)
        dr = m.dots(rest, color=P.TEAL, radius=0.028)
        self.play(FadeIn(m), Create(ecl), Create(gal), run_time=1.0)
        self.play(FadeIn(VGroup(dz, dn, dr), lag_ratio=0.02), run_time=1.3)
        cap = layout.say(self, f"We draw {len(pop)} Planet Nines from the predicted orbits.")

        cap = layout.say(
            self, f"ZTF already ruled out {100 * d['ztf']:.0f}%: the bright northern ones.",
            cap, hold=False)
        self.play(LaggedStart(*[x.animate.set_color(P.RED).set_opacity(0.45) for x in dz],
                              lag_ratio=0.004), run_time=2.6)
        self.wait(1.2)

        # 2. the DES footprint, and the few predicted planets inside it
        foot = VGroup(*[m.box(b["ra_lo"], b["ra_hi"], b["dec_lo"], b["dec_hi"], opacity=0.3,
                              stroke_width=0) for b in d["footprint"]])
        foot_lab = _readout("DES wide survey", f"{d['footprint_area_deg2']:,.0f} deg²",
                            f"{100 * d['footprint_sky_fraction']:.0f}% of the sky", P.PURPLE)
        foot_lab.next_to(m.frame, RIGHT, buff=0.35).align_to(m.frame, UP)
        self.play(FadeIn(foot, lag_ratio=0.3), FadeIn(foot_lab), run_time=1.0)
        cap = layout.say(
            self, f"DES reaches r = {d['depth_r']:.1f}, but only in this southern patch.",
            cap)
        depth_note = layout.label(
            f"ZTF: V = {d['ztf_depth_v']:.1f}\nobject completeness\n"
            f"DES: r = {d['depth_r']:.1f}\nsingle-band midpoint",
            font_size=16, color=P.SUBTLE)
        depth_note.next_to(foot_lab, DOWN, buff=0.22).align_to(foot_lab, LEFT)
        self.play(FadeIn(depth_note), run_time=0.5)
        cap = layout.say(self, "DES goes far deeper, in a different band and completeness convention.", cap)
        cross = _readout("orbits crossing it", f"{100 * d['crossing_fraction']:.0f}%",
                         f"paper: {100 * d['published_crossing_fraction']:.0f}%", P.TEAL)
        cross.next_to(depth_note, DOWN, buff=0.22)
        new_lab = layout.label("newly ruled out", font_size=17, color=P.RED)
        new_lab.next_to(cross, DOWN, buff=0.3)
        self.play(FadeIn(cross), run_time=0.5)
        self.play(LaggedStart(*[x.animate.set_color(P.RED).scale(1.8) for x in dn],
                              lag_ratio=0.05), FadeIn(new_lab), run_time=1.8)
        self.wait(1.4)
        self.play(FadeOut(VGroup(m, ecl, gal, dz, dn, dr, foot, foot_lab, depth_note, cross, new_lab, cap)),
                  run_time=0.4)

        # 3. deep enough for nearly all of them: the footprint is the limit
        r = np.array([s["r_mag"] for s in pop])
        is_z = np.array([s["p_ztf"] >= 0.5 for s in pop])
        is_n = np.array([s["p_ztf"] < 0.5 and s["p_des"] >= 0.5 for s in pop])
        edges = np.arange(16.0, 24.51, 0.5)
        nz, _ = np.histogram(r[is_z], bins=edges)
        nn, _ = np.histogram(r[is_n], bins=edges)
        na, _ = np.histogram(r, bins=edges)
        top = int(np.ceil(na.max() / 25.0) * 25)
        plot = Plot([16, 24.5], [0, top], [16, 17, 18, 19, 20, 21, 22, 23, 24],
                    list(range(0, top + 1, top // 5)),
                    "apparent magnitude r (fainter to the right)", "predicted planets",
                    centre=(-1.5, 0.45), width=8.0, height=4.2)
        b_z = _bars(plot, edges, nz, np.zeros_like(nz), P.RED, 0.45)
        b_n = _bars(plot, edges, nn, nz, P.TEAL, 0.5)
        b_r = _bars(plot, edges, na - nz - nn, nz + nn, P.TEAL, 0.5)
        key = VGroup(
            _key_row("ruled out by ZTF", P.RED, 0.45),
            _key_row("newly ruled out by DES", P.RED, 0.95),
            _key_row("still possible", P.TEAL, 0.5),
        ).arrange(DOWN, buff=0.14, aligned_edge=LEFT)
        rec = _readout("recovered if it crosses", f"{100 * d['recovery']:.0f}%",
                       f"paper: {100 * d['published_recovery']:.0f}%", P.PURPLE)
        uniq = _readout("new exclusion from DES", f"+{100 * d['des_unique']:.1f}%",
                        f"paper: +{100 * d['published_des_unique']:.0f}%", P.RED)
        side = VGroup(key, rec, uniq).arrange(DOWN, buff=0.28)
        side.to_edge(RIGHT, buff=0.5).align_to(plot.p(16, top), UP)
        self.play(FadeIn(plot), FadeIn(VGroup(b_z, b_n, b_r), lag_ratio=0.05),
                  FadeIn(VGroup(key[0], key[2])), run_time=1.4)

        comp = d["completeness"]
        c_line = plot.curve(comp["r_mag"], np.array(comp["fraction"]) * top, P.PURPLE,
                            stroke_width=2.5)
        c_lab = layout.label("DES detection efficiency, 0 to 100%", font_size=17,
                             color=P.PURPLE)
        c_lab.next_to(plot.p(24.5, top), UP + LEFT, buff=0.08)
        self.play(Create(c_line), FadeIn(c_lab), run_time=1.0)
        self.play(FadeIn(rec), run_time=0.5)
        cap = layout.say(self, "DES could see nearly all of them; most never cross its patch.")

        cap = layout.say(
            self, f"Together with ZTF, {100 * d['cumulative']:.0f}% of the predicted orbits "
            "are now ruled out.", cap, hold=False)
        self.play(LaggedStart(*[x.animate.set_fill(P.RED, opacity=0.95).set_stroke(P.RED)
                                for x in b_n], lag_ratio=0.15), FadeIn(key[1]), run_time=2.0)
        self.play(FadeIn(uniq), run_time=0.5)
        self.wait(2.0)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Deep but narrow: DES adds {100 * d['des_unique']:.1f}% to the "
            f"{100 * d['ztf']:.0f}% ZTF excluded.", settle=1.0)
