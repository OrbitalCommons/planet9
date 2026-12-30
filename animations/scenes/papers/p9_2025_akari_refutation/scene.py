"""Chen et al. (2025) -- a far-infrared search for Planet Nine using the AKARI
all-sky survey.

AKARI scanned each patch of sky again after six months. Over that interval a
planet at 300-800 AU shifts by 9-23 arcminutes of parallax, far more than its
orbital drift, so it shows up as a source that is steady for a day and absent
half a year later. The crate computes that motion; the search region, the
selection counts and the two candidates are the paper's, exported as labelled
published values. Everything is from anim.json -> papers ->
p9-2025-akari-refutation.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Circle,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    GrowFromCenter,
    Line,
    Polygon,
    Rectangle,
    Scene,
    Square,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, sky
from p9_manim.plot import Plot

CRATE = "p9-2025-akari-refutation"


def rows(items, font_size=17, buff=0.1):
    g = VGroup(*[layout.label(t, font_size=font_size, color=c) for t, c in items])
    return g.arrange(DOWN, buff=buff, aligned_edge=LEFT)


class AkariRefutation2025(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pub = d["published"]
        mo = d["motion"]
        near, far = d["search_distance_au"]
        lo, hi = d["parallax_range_arcmin"]
        pm_lo, pm_hi = d["proper_motion_range_arcmin"]
        months = layout.count_word(d["rescan_interval_months"])
        n_cands = layout.count_word(len(d["candidates"]), capital=True)

        self.add(paper.scene_header(CRATE))

        # 1. six months of motion: parallax dwarfs the orbital drift
        dist = np.array(mo["distance_au"])
        pl = Plot([200, 800], [0, 30], [200, 400, 600, 800], [0, 10, 20, 30],
                  "distance from the Sun (AU)", f"motion in {months} months (arcmin)", width=6.8,
                  height=4.2, centre=(-1.9, 0.5))
        par = pl.curve(dist, mo["parallax_arcmin"], P.ORANGE)
        drift = Polygon(
            *[pl.p(x, y) for x, y in zip(dist, mo["pm_perihelion_arcmin"])],
            *[pl.p(x, y) for x, y in zip(dist[::-1], mo["pm_circular_arcmin"][::-1])],
            stroke_width=1.0, color=P.BLUE).set_fill(P.BLUE, opacity=0.6)
        key_par = rows([
            ("shift seen from Earth:", P.ORANGE),
            (f"{lo:.0f}′ to {hi:.0f}′ at {far:.0f} to {near:.0f} AU", P.ORANGE),
            (f"paper: {pub['parallax_arcmin'][0]:.0f}′ to {pub['parallax_arcmin'][1]:.0f}′",
             P.FG),
        ])
        key_drift = rows([
            ("the planet's own motion:", P.BLUE),
            (f"{pm_lo:.1f}′ to {pm_hi:.1f}′", P.BLUE),
            (f"paper: {pub['proper_motion_arcmin'][0]:.1f}′ to "
             f"{pub['proper_motion_arcmin'][1]:.1f}′", P.FG),
        ])
        key = VGroup(key_par, key_drift).arrange(DOWN, buff=0.45, aligned_edge=LEFT)
        key.move_to([4.5, 1.2, 0])
        self.play(FadeIn(pl), run_time=0.8)
        cap = layout.say(self, f"AKARI scanned every field twice, {months} months apart",
                         hold=False)
        self.play(Create(par), FadeIn(key_par), run_time=1.5)
        self.wait(1.4)
        cap = layout.say(self, "In that time a distant planet jumps aside; its own motion "
                         "is tiny", cap, hold=False)
        self.play(FadeIn(drift), FadeIn(key_drift), run_time=1.2)
        self.wait(2.0)
        cap = layout.say(self, "So look for a source that is gone half a year later", cap)

        # 2. where they looked, and what the cuts leave
        region = d["region"]
        m = sky.SkyMap(width=5.6, dec_range=(-90, 90), centre=(-3.6, 0.9, 0.0))
        ecl, gal = m.reference_curves()
        box = m.box(region["ra_lo"], region["ra_hi"], region["dec_lo"], region["dec_hi"],
                    opacity=0.45)
        old = d["earlier_pair"]
        old_mark = Circle(radius=0.1, color=P.FG, stroke_width=2.5).move_to(
            m.p(old["iras_ra_deg"], old["iras_dec_deg"]))
        map_key = VGroup(
            VGroup(Square(side_length=0.2, color=P.PURPLE, stroke_width=1.5)
                   .set_fill(P.PURPLE, opacity=0.45),
                   layout.label("search region", font_size=17, color=P.PURPLE))
            .arrange(RIGHT, buff=0.12),
            VGroup(Circle(radius=0.1, color=P.FG, stroke_width=2.5),
                   layout.label("the earlier IRAS-AKARI pair", font_size=17, color=P.FG))
            .arrange(RIGHT, buff=0.12),
        ).arrange(DOWN, buff=0.14, aligned_edge=LEFT)
        map_key.next_to(m, DOWN, buff=0.3)
        steps = d["funnel"]
        table = VGroup()
        for k, st in enumerate(steps):
            last = k == len(steps) - 1
            col = P.GREEN if last else P.FG
            n = layout.label(f"{st['n']:,}", font_size=20, color=col, weight="BOLD")
            t = layout.label(st["label"], font_size=16, color=col)
            table.add(VGroup(n, t).arrange(DOWN, buff=0.05, aligned_edge=LEFT))
        table.arrange(DOWN, buff=0.2, aligned_edge=LEFT).move_to([3.4, 0.45, 0])
        self.play(FadeOut(VGroup(pl, par, drift, key)), FadeOut(cap), FadeIn(m), run_time=0.9)
        self.play(Create(ecl), Create(gal), FadeIn(box), FadeIn(map_key[0]), run_time=0.9)
        cap = layout.say(self, "They searched the patch where simulations place the planet",
                         hold=False)
        self.play(FadeIn(old_mark, scale=1.5), FadeIn(map_key[1]), run_time=0.6)
        self.wait(1.6)
        cap = layout.say(self, "Each cut removes known or unreliable sources (counts: paper)",
                         cap, hold=False)
        for row in table[:-1]:
            self.play(FadeIn(row, shift=DOWN * 0.12), run_time=0.6)
        self.wait(1.2)

        # 3. the two that remain, to scale
        cands = d["candidates"]
        ra0 = float(np.mean([c["ra_deg"] for c in cands]))
        dec0 = float(np.mean([c["dec_deg"] for c in cands]))
        k_deg = 1.25                       # scene units per degree
        centre = np.array([-3.6, 0.55, 0.0])
        frame = Rectangle(width=6.2, height=4.5, color=P.PURPLE, stroke_width=1.6)
        frame.set_fill("#16171f", opacity=1.0).move_to(centre)
        title = layout.label("close-up inside the search region", font_size=16, color=P.SUBTLE)
        title.next_to(frame, DOWN, buff=0.15)
        spots = [centre + k_deg * np.array(
            [-(c["ra_deg"] - ra0) * np.cos(np.radians(dec0)), c["dec_deg"] - dec0, 0.0])
            for c in cands]
        order = np.argsort([-s[1] for s in spots])     # upper one first
        dots = VGroup(*[Dot(s, radius=0.08, color=P.GREEN) for s in spots])
        reach = VGroup(*[Circle(radius=k_deg * hi / 60, color=P.ORANGE, stroke_width=2)
                         .set_fill(P.ORANGE, opacity=0.12).move_to(s) for s in spots])
        tags = VGroup()
        for rank, k in enumerate(order):
            tag = layout.label(f"seen once, {cands[k]['epoch']}", font_size=17, color=P.GREEN)
            tags.add(tag.next_to(reach[k], UP if rank == 0 else DOWN, buff=0.12))
        sep = d["pair_separation_arcmin"]
        along = (spots[1] - spots[0]) / np.linalg.norm(spots[1] - spots[0])
        tie = Line(spots[0] + along * 0.14, spots[1] - along * 0.14, color=P.FG,
                   stroke_width=2)
        tie_lab = layout.label(f"{sep / 60:.1f}° apart", font_size=18, color=P.FG,
                               weight="BOLD")
        normal = np.array([-along[1], along[0], 0.0])
        if normal[1] < 0:
            normal = -normal
        tie_lab.move_to(0.5 * (spots[0] + spots[1]) + normal * 0.45)
        reach_lab = rows([("how far parallax can", P.ORANGE),
                          (f"move a planet: {hi / 60:.1f}°", P.ORANGE)])
        reach_lab.move_to(frame.get_corner(UP + LEFT) + np.array([1.5, -0.55, 0]))
        self.play(FadeOut(VGroup(m, ecl, gal, box, old_mark, map_key)), FadeOut(cap),
                  FadeIn(frame), FadeIn(title), run_time=0.9)
        self.play(FadeIn(dots, scale=1.6), FadeIn(tags), FadeIn(table[-1]), run_time=0.8)
        cap = layout.say(self, f"{n_cands} candidates are left, each seen on a single date",
                         hold=False)
        self.wait(2.2)
        cap = layout.say(
            self, f"They lie {sep / 60:.1f}° apart; parallax moves a planet "
            f"{hi / 60:.1f}° at most", cap, hold=False)
        self.play(*[GrowFromCenter(c) for c in reach], FadeIn(reach_lab), run_time=1.0)
        self.play(Create(tie), FadeIn(tie_lab), run_time=0.9)
        self.wait(2.2)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"{n_cands} new far-infrared candidates, neither confirmed by a second sighting.",
            settle=1.0)
