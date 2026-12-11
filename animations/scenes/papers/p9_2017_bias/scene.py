"""Brown (2017) -- observational bias and the clustering of distant eccentric
Kuiper belt objects.

Distant eccentric objects are bright enough to find only near perihelion, so
where the surveys looked decides which perihelion directions can be found at
all. The paper models that bias and asks how often it alone aligns ten orbits
as well as the real ones. The sky positions, the bias curve, the Monte Carlo
distributions and the probabilities are the crate's own (anim.json -> papers ->
p9-2017-bias); the crate's bias is a simplified stand-in for the paper's
survey-by-survey model, which the scene says in a caption, and its numbers sit
beside the published ones. The published perihelion-only chance comes from the
ledger.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    Indicate,
    Line,
    Rectangle,
    Scene,
    VGroup,
    VMobject,
)

import p9_manim as P
from p9_manim import dataio, layout, ledger, paper, sky, timing, widgets

CRATE = "p9-2017-bias"


def step_outline(ax, edges, counts, color, stroke_width=2.5):
    """A histogram drawn as a stepped outline, so it reads through a filled one."""
    pts = [ax.c2p(edges[0], 0)]
    for k, n in enumerate(counts):
        pts += [ax.c2p(edges[k], n), ax.c2p(edges[k + 1], n)]
    pts.append(ax.c2p(edges[-1], 0))
    m = VMobject(color=color, stroke_width=stroke_width)
    m.set_points_as_corners(pts)
    return m


def swatch_row(swatch, text, color, font_size=18):
    return VGroup(swatch, layout.label(text, font_size=font_size, color=color)).arrange(
        RIGHT, buff=0.15)


def dip_label(ax, lon, text, y_top):
    """A label above the plot's ceiling with a dashed leader down into a dip,
    so it never sits on the curve."""
    lab = layout.label(text, font_size=17, color=P.PURPLE)
    lab.next_to(ax.c2p(lon, y_top), UP, buff=0.04)
    lead = DashedLine(ax.c2p(lon, y_top), ax.c2p(lon, 0.0), color=P.PURPLE, stroke_width=1.5,
                      dash_length=0.06).set_stroke(opacity=0.7)
    return VGroup(lead, lab)


class Bias2017(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        objs = d["objects"]
        bias = d["bias"]
        chance = d["chance"]
        paper_p_varpi = float(ledger.entry(CRATE)["result"]["published"])
        n_word = layout.count_word(d["n_sample"])

        self.add(paper.scene_header(CRATE))

        # 1. where the ten objects were when they could be found
        m = sky.SkyMap(width=12.0, dec_range=(-60, 60), centre=(0.0, 0.6, 0.0))
        ecl, gal = m.reference_curves()
        spots = VGroup(*[Dot(m.p(o["peri_ra_deg"], o["peri_dec_deg"]), radius=0.08,
                             color=P.GREEN) for o in objs])
        key = m.legend([("ecliptic", P.ORANGE), ("galactic plane ±10°", P.PURPLE),
                        ("perihelion of a distant object", P.GREEN)], font_size=17)
        key.next_to(m.frame, DOWN, buff=0.7)
        self.play(FadeIn(m), Create(ecl), Create(gal), FadeIn(key), run_time=1.2)
        cap = layout.say(self, f"Where the {d['n_sample']} known orbits beyond "
                               f"{d['a_min_au']:.0f} AU come to "
                               f"perihelion", hold=False)
        self.play(FadeIn(spots, lag_ratio=0.15), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0.1)
        cap = layout.say(self, "They are seen only near perihelion, and seldom in the Milky Way",
                         cap, hold=False)
        self.play(Indicate(gal, color=P.PURPLE, scale_factor=1.0), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.0)
        beat1 = VGroup(m, ecl, gal, spots, key, cap)

        # 2. the modelled bias against longitude of perihelion
        ax, labels = widgets.labeled_axes(
            [0, 360, 45], [0, 1.4, 0.2], x_label="longitude of perihelion (degrees)",
            y_label="relative chance of discovery", y_rotate=True, numbers=True,
            x_length=10.5, y_length=4.4, shift_down=-0.3)
        curve = widgets.curve(ax, bias["lon_deg"], bias["weight"], color=P.PURPLE)
        dips = sorted(zip(bias["weight"], bias["lon_deg"]))
        deep = dips[0][1]
        shallow = next(lon for w, lon in dips if abs(lon - deep) > 90)
        dip_labs = VGroup(dip_label(ax, deep, "toward the galactic centre", 1.12),
                          dip_label(ax, shallow, "Milky Way, anticentre", 1.12))
        self.play(FadeOut(beat1), run_time=0.4)
        self.play(Create(ax), FadeIn(labels), run_time=0.6)
        cap = layout.say(self, "The modelled bias: perihelia in the Milky Way are hard to find",
                         hold=False)
        self.play(Create(curve), run_time=1.1)
        self.play(FadeIn(dip_labs), run_time=0.6)
        timing.hold_to_read(self, cap, settle=0.1)

        marks = VGroup(*[
            Line(ax.c2p(o["varpi_deg"], 1.08), ax.c2p(o["varpi_deg"], 1.24), color=P.GREEN,
                 stroke_width=4) for o in objs])
        marks_lab = layout.label(f"the {n_word} real orbits", font_size=18, color=P.GREEN)
        marks_lab.next_to(ax.c2p(d["mean_varpi_deg"] + 60, 1.24), UP, buff=0.08)
        inside = sum(1 for o in objs
                     if abs((o["varpi_deg"] - d["mean_varpi_deg"] + 180) % 360 - 180) < 90)
        cap = layout.say(self, f"{inside} of the {n_word} point within 90° of longitude "
                               f"{d['mean_varpi_deg']:.0f}°", cap, hold=False)
        self.play(FadeOut(dip_labs), FadeIn(marks, lag_ratio=0.1), FadeIn(marks_lab),
                  run_time=1.0)
        timing.hold_to_read(self, cap, settle=0.2)
        beat2 = VGroup(ax, labels, curve, marks, marks_lab, cap)

        # 3. how often the bias alone aligns ten orbits this well
        edges = np.array(chance["edges"])
        flat = 100 * np.array(chance["uniform"])
        skew = 100 * np.array(chance["biased"])
        top = float(np.ceil(max(flat.max(), skew.max())))
        ax2, labels2 = widgets.labeled_axes(
            [0, 1, 0.2], [0, top, 2], x_label=f"how well {n_word} orbits line up (0 to 1)",
            y_label="share of random samples (%)", y_rotate=True, numbers=True,
            x_length=6.4, y_length=4.2, shift_down=-0.3)
        plot = VGroup(ax2, labels2).shift(LEFT * 2.75)
        bars_skew = widgets.histogram(ax2, edges, skew, color=P.PURPLE, opacity=0.45)
        bars_flat = step_outline(ax2, edges, flat, color=P.FG)
        seen = DashedLine(ax2.c2p(d["r_bar"], 0), ax2.c2p(d["r_bar"], top), color=P.GREEN,
                          stroke_width=3)
        seen_lab = layout.label(f"the {n_word} real orbits", font_size=18, color=P.GREEN)
        seen_lab.next_to(seen.get_end(), UP, buff=0.08)
        col = 1.3
        leg_flat = swatch_row(Line(LEFT * 0.2, RIGHT * 0.2, color=P.FG, stroke_width=2.5),
                              "no bias: any direction equally likely", P.FG)
        leg_skew = swatch_row(Rectangle(width=0.4, height=0.2, stroke_width=0)
                              .set_fill(P.PURPLE, opacity=0.6),
                              "with the modelled survey bias", P.PURPLE)
        VGroup(leg_flat, leg_skew).arrange(DOWN, buff=0.18, aligned_edge=LEFT).move_to(
            [col, 2.55, 0], aligned_edge=UP + LEFT)
        rows = VGroup(
            layout.label("chance of lining up this well", font_size=18, color=P.FG),
            layout.label(f"no bias:  {100 * chance['p_uniform']:.1f}%", font_size=20),
            layout.label(f"with bias:  {100 * d['p_varpi']:.1f}%", font_size=22,
                         color=P.PURPLE, weight="BOLD"),
        ).arrange(DOWN, buff=0.18, aligned_edge=LEFT)
        rows.move_to([col, 1.45, 0], aligned_edge=UP + LEFT)
        paper_row = layout.label(f"paper, full survey model:  {100 * paper_p_varpi:.1f}%",
                                 font_size=20, color=P.FG)
        paper_row.next_to(rows, DOWN, buff=0.18, aligned_edge=LEFT)
        both = VGroup(
            layout.label(f"with ω aligned too:  {100 * d['p_combined']:.3f}%", font_size=22,
                         color=P.GREEN, weight="BOLD"),
            layout.label(f"paper, with orbital poles:  {100 * d['published_p_combined']:.3f}%",
                         font_size=20, color=P.FG),
        ).arrange(DOWN, buff=0.18, aligned_edge=LEFT)
        both.next_to(paper_row, DOWN, buff=0.4, aligned_edge=LEFT)

        self.play(FadeOut(beat2), run_time=0.4)
        self.play(Create(ax2), FadeIn(labels2), run_time=0.6)
        cap = layout.say(self, f"Line up {n_word} random orbits many times: "
                               "how well do they align?",
                         hold=False)
        self.play(Create(bars_flat), FadeIn(leg_flat), run_time=1.1)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.0)
        cap = layout.say(self, "With the survey bias, chance alignments come out stronger",
                         cap, hold=False)
        self.play(FadeIn(bars_skew, lag_ratio=0.05), FadeIn(leg_skew), run_time=1.1)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.0)
        cap = layout.say(self, "Still, few random sets reach the real orbits' alignment", cap,
                         hold=False)
        self.play(Create(seen), FadeIn(seen_lab), run_time=0.8)
        self.play(FadeIn(rows, lag_ratio=0.25), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.0)
        cap = layout.say(self, "This bias is a simplified stand-in; the paper modelled each "
                               "survey", cap, hold=False)
        self.play(FadeIn(paper_row), run_time=0.8)
        timing.hold_to_read(self, cap, settle=0.0)
        cap = layout.say(self, "Require a second alignment as well, and chance all but "
                               "vanishes", cap, hold=False)
        self.play(FadeIn(both, lag_ratio=0.3), run_time=1.0)
        timing.hold_to_read(self, cap, settle=0.2)
        self.play(FadeOut(cap), run_time=0.4)

        layout.show_takeaway(
            self, "Bias makes alignment more likely, but it remains rare in this model.",
            settle=1.0)
