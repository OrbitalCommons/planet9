"""Phan et al. (2025) -- a search for Planet Nine with IRAS and AKARI data.

Two far-infrared all-sky catalogues taken 23 years apart. A bound planet at
500-700 AU moves 42'-69.6' between them, so the search pairs an IRAS source
with an AKARI source that far away and with compatible fluxes. One pair
survives. The scene draws the crate's two-epoch motion model, the candidate's
real catalogue positions, and the far-infrared brightness the thermal model
predicts. Everything is from anim.json -> papers -> p9-2025-iras-akari.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Annulus,
    Arrow,
    Circle,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    GrowArrow,
    GrowFromEdge,
    Line,
    Polygon,
    Scene,
    Square,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, ledger, paper, sky
from p9_manim.plot import Plot

CRATE = "p9-2025-iras-akari"
CENTRE = (-1.9, 0.5)


def rows(items, font_size=17, buff=0.2):
    """Stacked (text, colour) lines, left aligned."""
    g = VGroup(*[layout.label(t, font_size=font_size, color=c) for t, c in items])
    return g.arrange(DOWN, buff=buff, aligned_edge=LEFT)


class IrasAkari2025(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        cand = d["candidate"]
        pub = d["published"]
        # the separation printed in the paper's Table 2, from the ledger entry
        pub_sep = float(ledger.entry(CRATE)["result"]["published"])
        win_lo, win_hi = d["window_arcmin"]
        d_lo, d_hi = d["window_distance_au"]

        self.add(paper.scene_header(CRATE))

        # 1. how far a bound planet moves in 23 years
        s = d["separation"]
        dist = np.array(s["distance_au"])
        x_lo, x_hi, y_hi = 350, 950, 120
        pl = Plot([x_lo, x_hi], [0, y_hi], [350, 550, 750, 950], [0, 30, 60, 90, 120],
                  "distance from the Sun (AU)", "motion between the surveys (arcmin)",
                  width=6.8, height=4.2, centre=CENTRE)
        top = [pl.p(x, y) for x, y in zip(dist, s["max_arcmin"])]
        bottom = [pl.p(x, y) for x, y in zip(dist, s["min_arcmin"])]
        band = Polygon(*top, *bottom[::-1], stroke_width=0).set_fill(P.BLUE, opacity=0.2)
        circ = pl.curve(dist, s["circular_arcmin"], P.BLUE)
        window = pl.band(x_lo, x_hi, win_lo, win_hi, P.PURPLE, opacity=0.25)
        key = rows([
            ("any bound orbit, any season", P.BLUE),
            ("circular orbit (line)", P.BLUE),
            (f"search window {win_lo:.0f}′ to {win_hi:.1f}′", P.PURPLE),
        ])
        key.move_to([4.55, 2.0, 0])
        self.play(FadeIn(pl), run_time=0.8)
        cap = layout.say(
            self, f"Two sky surveys, {d['iras']['year']} and {d['akari']['year']}: "
            "a far planet drifts between them", hold=False)
        self.play(GrowFromEdge(band, LEFT), Create(circ), FadeIn(key[0]), FadeIn(key[1]),
                  run_time=1.6)
        self.wait(1.8)
        edges = VGroup(pl.vline(d_lo, P.PURPLE, y_from=0, y_to=win_hi, stroke_width=2),
                       pl.vline(d_hi, P.PURPLE, y_from=0, y_to=win_lo, stroke_width=2))
        note = rows([
            ("that motion means a planet at", P.FG),
            (f"{d_lo:.0f} to {d_hi:.0f} AU", P.PURPLE),
            (f"paper: {pub['distance_au'][0]:.0f} to {pub['distance_au'][1]:.0f} AU", P.FG),
        ], buff=0.12)
        note.next_to(key, DOWN, buff=0.5, aligned_edge=LEFT)
        cap = layout.say(self, "The search pairs up sources that have moved this far", cap,
                         hold=False)
        self.play(GrowFromEdge(window, LEFT), FadeIn(key[2]), run_time=1.0)
        self.play(Create(edges), FadeIn(note), run_time=0.8)
        self.wait(2.2)

        # 2. the pair that survives, at its catalogue positions
        centre = np.array([-3.4, 0.25, 0.0])
        half, span = 2.35, 80.0            # panel half-size (scene units), arcmin
        k = half / span
        frame = Square(side_length=2 * half, color=P.MUTED, stroke_width=1.4)
        frame.set_fill("#16171f", opacity=1.0).move_to(centre)
        ring = Annulus(inner_radius=win_lo * k, outer_radius=win_hi * k, color=P.PURPLE,
                       fill_opacity=0.16, stroke_width=0).move_to(centre)
        ring_edges = VGroup(
            Circle(radius=win_lo * k, color=P.PURPLE, stroke_width=1.2).move_to(centre),
            Circle(radius=win_hi * k, color=P.PURPLE, stroke_width=1.2).move_to(centre))
        p_iras = centre
        p_akari = centre + k * np.array([-cand["delta_ra_arcmin"], cand["delta_dec_arcmin"], 0])
        dot_i = Dot(p_iras, radius=0.09, color=P.GREEN)
        dot_a = Dot(p_akari, radius=0.09, color=P.GREEN)
        lab_i = layout.label(f"IRAS {d['iras']['year']}", font_size=17, color=P.GREEN)
        lab_i.next_to(dot_i, UP, buff=0.12)
        lab_a = layout.label(f"AKARI {d['akari']['year']}", font_size=17, color=P.GREEN)
        lab_a.next_to(dot_a, DOWN, buff=0.12)
        move = Arrow(p_iras, p_akari, buff=0.12, color=P.FG, stroke_width=2.5,
                     max_tip_length_to_length_ratio=0.12)
        bar_arcmin = 30
        bar = Line(centre + [-half + 0.25, -half + 0.3, 0],
                   centre + [-half + 0.25 + bar_arcmin * k, -half + 0.3, 0], color=P.FG,
                   stroke_width=2)
        bar_lab = layout.label(f"{bar_arcmin}′", font_size=16, color=P.FG)
        bar_lab.next_to(bar, UP, buff=0.06)
        panel = VGroup(frame, ring, ring_edges, bar, bar_lab)

        m = sky.SkyMap(width=5.2, dec_range=(-90, 90), centre=(3.6, 1.55, 0.0))
        ecl, gal = m.reference_curves()
        here = Circle(radius=0.14, color=P.GREEN, stroke_width=3).move_to(
            m.p(cand["iras_ra_deg"], cand["iras_dec_deg"]))
        facts = rows([
            (f"moved {cand['separation_arcmin']:.1f}′   (paper: {pub_sep:.1f}′)", P.FG),
            (f"{cand['distance_circular_au']:.0f} AU away if the orbit is circular,", P.BLUE),
            (f"up to {cand['distance_au']:.0f} AU if eccentric", P.BLUE),
        ], buff=0.14)
        facts.move_to([3.6, -1.6, 0])
        self.play(FadeOut(VGroup(pl, band, circ, window, key, edges, note)), FadeOut(cap),
                  FadeIn(panel), FadeIn(m), run_time=0.9)
        self.play(Create(ecl), Create(gal), FadeIn(dot_i), FadeIn(lab_i), Create(here),
                  run_time=0.9)
        cap = layout.say(
            self, f"{pub['pairs']} pairs pass the cuts. Only {pub['good']} survives "
            "a look at the images.", hold=False)
        self.play(GrowArrow(move), run_time=1.2)
        self.play(FadeIn(dot_a, scale=1.6), FadeIn(lab_a), run_time=0.5)
        self.play(FadeIn(facts, lag_ratio=0.2), run_time=0.9)
        self.wait(2.0)
        cap = layout.say(
            self, f"But unrelated sources alone give about {d['chance_pairs']:.0f} "
            "pairs this far apart", cap)

        # 3. is a planet bright enough to be in IRAS at all?
        f = d["flux"]
        fd = np.array(f["distance_au"])
        f_lo, f_hi, y3 = 300, 900, 0.8
        pl3 = Plot([f_lo, f_hi], [0, y3], [300, 500, 700, 900], [0, 0.2, 0.4, 0.6, 0.8],
                   "distance from the Sun (AU)", "flux at 60 µm (Jy)", width=6.8, height=4.2,
                   centre=CENTRE)
        mass = sorted({c["mass_earth"] for c in f["curves"]})[1]
        curves, tags = VGroup(), VGroup()
        for c in f["curves"]:
            if c["mass_earth"] != mass:
                continue
            curves.add(pl3.curve(fd, c["f60_jy"], P.BLUE))
            tag = layout.label(f"{c['t_eff']:.0f} K", font_size=17, color=P.BLUE)
            tag.next_to(pl3.p(fd[-1], c["f60_jy"][-1]), RIGHT, buff=0.14)
            tags.add(tag)
        # the cold curves end close together: keep their tags a line apart
        stack = sorted(tags, key=lambda t: t.get_y())
        for lower, upper in zip(stack, stack[1:]):
            if upper.get_y() - lower.get_y() < 0.32:
                upper.set_y(lower.get_y() + 0.32)
        lim = d["iras"]["limit_jy"]
        limit = pl3.hline(lim, P.PURPLE, stroke_width=2)
        seen = Line(pl3.p(cand["distance_circular_au"], cand["iras_flux_60"]),
                    pl3.p(cand["distance_au"], cand["iras_flux_60"]), color=P.GREEN,
                    stroke_width=7)
        key3 = rows([
            (f"a {mass:.0f} M⊕ planet's own heat", P.BLUE),
            (f"faintest IRAS can see: {lim:.1f} Jy", P.PURPLE),
            (f"the candidate: {cand['iras_flux_60']:.2f} Jy", P.GREEN),
        ])
        key3.move_to([4.7, 1.7, 0])
        self.play(FadeOut(VGroup(panel, m, ecl, gal, here, dot_i, dot_a, lab_i, lab_a, move,
                                 facts)), FadeOut(cap), FadeIn(pl3), run_time=0.9)
        self.play(*[Create(c) for c in curves], FadeIn(key3[0]), run_time=1.4)
        self.play(FadeIn(tags), Create(limit), FadeIn(key3[1]), run_time=0.7)
        cap = layout.say(
            self, f"Only a planet as warm as {d['temperatures_k'][-1]:.0f} K "
            "would be this bright", hold=False)
        self.play(Create(seen), FadeIn(key3[2]), run_time=0.9)
        self.wait(2.4)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"One pair fits a planet at {pub['distance_au'][0]:.0f} to "
                  f"{pub['distance_au'][1]:.0f} AU. Two sightings cannot confirm it.",
            settle=1.0)
