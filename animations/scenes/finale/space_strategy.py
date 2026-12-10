"""Finale -- where a small space telescope should image.

WhereToImage walks the sky: the probability nobody else will collect, the three
regions the reference campaign images and why each is there. WhatItBuys shows
the return on telescope time under each planning stance, the campaign calendar,
and ends on the whole prediction split into what is ruled out, what Rubin will
search and what is left for space. Everything is read from
figures/space_strategy.json, written by ``cargo run -p p9-space-strategy``.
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
    Line,
    Polygon,
    Rectangle,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, sky
from p9_manim.plot import Plot

ZONE_COLOURS = {
    "Anticentre crossing": P.ORANGE,
    "North of Rubin": P.TEAL,
    "Galactic-centre crossing": P.PURPLE,
}
# where each zone's name card sits relative to its tiles
CARD_SIDE = {
    "Anticentre crossing": UP,
    "North of Rubin": UP,
    "Galactic-centre crossing": DOWN,
}
MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
          "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]


def _season(months):
    """'Jul Jun' -> 'Jun–Jul': the span of a zone's opposition months, read
    around the year starting in September."""
    idx = sorted((MONTHS.index(m) for m in months.split()), key=lambda k: (k - 8) % 12)
    names = [MONTHS[k] for k in idx]
    return names[0] if len(names) == 1 else f"{names[0]}–{names[-1]}"


def _header(text):
    badge = layout.concept_badge("FINALE")
    title = layout.label(text, font_size=24, color=P.FG, weight="BOLD")
    title.to_edge(UP, buff=0.32)
    return VGroup(badge, title)


def _tile(m, t, colour, opacity=0.0, stroke=1.4):
    a = m.p(t["ra_deg"] - t["ra_width_deg"] / 2, t["dec_deg"] - t["dec_height_deg"] / 2)
    b = m.p(t["ra_deg"] + t["ra_width_deg"] / 2, t["dec_deg"] + t["dec_height_deg"] / 2)
    poly = Polygon(a, [b[0], a[1], 0], b, [a[0], b[1], 0], color=colour, stroke_width=stroke)
    return poly.set_fill(colour, opacity=opacity)


class WhereToImage(Scene):
    def construct(self):
        d = dataio.space_strategy()
        self.add(_header("Space plan: oriented orbits and crowded fields"))

        m = sky.SkyMap(width=12.0, dec_range=(-60, 60), centre=(0.0, 0.05, 0.0))
        ecl, gal = m.reference_curves()
        self.play(FadeIn(m), run_time=0.7)
        self.play(Create(ecl), Create(gal), run_time=0.9)

        # 1. what is left for anyone
        cells = d["sky"]
        dens = np.array([c["unique"] / (c["ra_width_deg"] * c["dec_height_deg"]) for c in cells])
        peak = dens.max()
        shade = VGroup()
        for c, f in zip(cells, np.sqrt(dens / peak)):
            if f >= 0.12 and m.inside(c["dec_deg"]):
                shade.add(_tile(m, c, P.ORANGE, opacity=0.75 * f, stroke=0))
        stance = d["policies"][2]
        ground_pct, rubin_pct, space_pct = stance["partition"]["whole_percent"]
        cap = layout.say(
            self, f"Oriented orbits plus crowding: {ground_pct}% "
            "excluded through PS1 2024", hold=False)
        self.play(FadeIn(shade, lag_ratio=0.002), run_time=1.6)
        self.wait(1.2)

        # 2. Rubin's reach
        rb = dataio.section("preface")["finale"]["rubin"]
        rubin = Line(m.p(180.0 + 179.9, rb["dec_max"]), m.p(180.0 - 179.9, rb["dec_max"]),
                     color=P.PURPLE, stroke_width=2.2)
        rubin_lab = layout.label(f"Rubin's limit, {rb['dec_max']:+.0f}°", font_size=16,
                                 color=P.PURPLE, weight="BOLD")
        rubin_lab.next_to(m.p(345, rb["dec_max"]), UP, buff=0.08).align_to(m.frame, LEFT)
        rubin_lab.shift(RIGHT * 0.15)
        cap = layout.say(
            self, f"Including Rubin's northern spur leaves {space_pct}% "
            "for space searches", cap, hold=False)
        self.play(Create(rubin), FadeIn(rubin_lab), run_time=1.0)
        self.wait(1.6)

        # 3. the three regions, one at a time
        card = None
        for zone in d["zones"]:
            colour = ZONE_COLOURS[zone["zone"]]
            tiles = VGroup(*[_tile(m, t, colour, opacity=0.18)
                             for t in d["tiles"] if t["zone"] == zone["zone"]])
            name = layout.label(zone["zone"], font_size=18, color=colour, weight="BOLD")
            facts = layout.label(
                f"{zone['area_deg2']:.0f} deg²  ·  {zone['hours']:.0f} h  ·  "
                f"{_season(zone['opposition_months'])}  ·  planet V {zone['median_v']:.1f}",
                font_size=16, color=P.FG)
            new_card = VGroup(name, facts).arrange(DOWN, buff=0.08, aligned_edge=LEFT)
            new_card.add_background_rectangle(color=P.BG, opacity=0.85, buff=0.07)
            new_card.next_to(tiles, CARD_SIDE[zone["zone"]], buff=0.15)
            if new_card.get_right()[0] > 6.6:
                new_card.shift(LEFT * (new_card.get_right()[0] - 6.6))
            if new_card.get_left()[0] < -6.6:
                new_card.shift(RIGHT * (-6.6 - new_card.get_left()[0]))
            cap = layout.say(self, f"{zone['why'][0].upper()}{zone['why'][1:]}", cap,
                             hold=False)
            swap = [FadeOut(card)] if card is not None else []
            self.play(FadeIn(tiles, lag_ratio=0.01), FadeIn(new_card), *swap, run_time=1.2)
            self.wait(2.2)
            self.play(tiles.animate.set_fill(opacity=0.06), run_time=0.4)
            card = new_card
        self.play(FadeOut(cap), FadeOut(card), run_time=0.3)

        layout.show_takeaway(
            self,
            f"Three regions, {d['reference_area_deg2']:.0f} deg², "
            f"{d['reference_hours']:.0f} hours: sky only a sharp telescope can search.",
            settle=1.0)


class WhatItBuys(Scene):
    def construct(self):
        d = dataio.space_strategy()
        stance = d["policies"][2]
        hours_ref = d["reference_hours"]
        self.add(_header("What telescope time buys"))

        # 1. return against hours, by planning stance
        budgets = d["budgets_h"]
        top = max(max(p["captured"]) for p in d["policies"]) * 100
        ymax = int(np.ceil(top / 5.0) * 5)
        pl = Plot([0, budgets[-1]], [0, ymax], range(0, int(budgets[-1]) + 1, 2000),
                  range(0, ymax + 1, 5), "space-telescope hours",
                  "chance of finding Planet Nine (%)", width=6.8, height=4.2,
                  centre=(-1.9, 0.5), x_fmt="{:,.0f}")
        colours = [P.PURPLE, P.ORANGE, P.TEAL]
        curves, legend = VGroup(), VGroup()
        for pol, col in zip(d["policies"][:3], colours):
            xs = [0.0] + list(budgets)
            ys = [0.0] + [100 * c for c in pol["captured"]]
            curves.add(pl.curve(xs, ys, col, stroke_width=3.2))
            legend.add(VGroup(
                layout.label(pol["policy"], font_size=17, color=col, weight="BOLD"),
                layout.label(f"{pol['partition']['whole_percent'][2]}% of the prediction in play",
                             font_size=16, color=P.FG),
            ).arrange(DOWN, buff=0.06, aligned_edge=LEFT))
        legend.arrange(DOWN, buff=0.32, aligned_edge=LEFT).move_to([4.7, 1.1, 0])
        self.play(FadeIn(pl), Create(curves[0]), FadeIn(legend[0]), run_time=1.0)
        cap = layout.say(self, "More telescope hours find the planet on more orbits",
                         hold=False)
        for curve, row in zip(curves[1:], legend[1:]):
            self.play(Create(curve), FadeIn(row), run_time=1.0)
        self.wait(0.8)
        cap = layout.say(self, "Racing Rubin everywhere buys the most, but mostly by "
                         "duplicating Rubin", cap, hold=False)
        self.wait(2.0)

        got = 100 * d["reference_captured"]
        ref = Dot(pl.p(hours_ref, got), radius=0.1, color=P.FG)
        ref_lab = layout.label("reference campaign", font_size=17, color=P.FG, weight="BOLD")
        ref_lab.next_to(ref, DOWN + RIGHT, buff=0.08)
        drops = VGroup(pl.vline(hours_ref, P.FG, y_from=0, y_to=got, stroke_width=2),
                       pl.hline(got, P.FG, x_from=0, x_to=hours_ref, stroke_width=2))
        cap = layout.say(
            self, f"The reference plan concedes Rubin's sky: {hours_ref:,.0f} hours buy a "
            f"{got:.1f}% chance", cap, hold=False)
        self.play(FadeIn(ref, scale=1.8), FadeIn(ref_lab), Create(drops), run_time=0.9)
        self.wait(2.2)

        # 2. the calendar
        order = [(k + 6) % 12 for k in range(12)]
        by_zone = {z: [0.0] * 12 for z in ZONE_COLOURS}
        for t in d["tiles"]:
            by_zone[t["zone"]][t["opposition_month"] - 1] += t["hours"]
        peak = int(np.ceil(max(d["hours_by_month"]) / 100.0) * 100)
        cal = Plot([0, 12], [0, peak], [], range(0, peak + 1, 100), "month of opposition",
                   "telescope hours per month", width=9.6, height=3.9, centre=(0.4, 0.6))
        months = VGroup()
        zone_bars = {z: VGroup() for z in ZONE_COLOURS}
        for slot, month in enumerate(order):
            base = 0.0
            for zone, col in ZONE_COLOURS.items():
                h = by_zone[zone][month]
                if h > 0:
                    a, b = cal.p(slot + 0.15, base), cal.p(slot + 0.85, base + h)
                    bar = Polygon(a, [b[0], a[1], 0], b, [a[0], b[1], 0], stroke_width=0)
                    zone_bars[zone].add(bar.set_fill(col, opacity=0.85))
                    base += h
            months.add(layout.label(MONTHS[month], font_size=16, color=P.SUBTLE)
                       .next_to(cal.p(slot + 0.5, 0), DOWN, buff=0.12))
        key = VGroup(*[layout.label(z, font_size=17, color=c, weight="BOLD")
                       for z, c in ZONE_COLOURS.items()]).arrange(DOWN, buff=0.14,
                                                                   aligned_edge=LEFT)
        key.move_to(cal.p(2.9, 0.75 * peak))
        self.play(FadeOut(VGroup(pl, curves, legend, ref, ref_lab, drops)), FadeOut(cap),
                  FadeIn(cal), FadeIn(months), run_time=0.9)
        cap = layout.say(self, "Each region is imaged at opposition, when the planet drifts "
                         "fastest", hold=False)
        for row, zone in zip(key, ZONE_COLOURS):
            self.play(*[GrowFromEdge(b, DOWN) for b in zone_bars[zone]], FadeIn(row),
                      run_time=0.8)
        self.wait(1.0)
        cap = layout.say(
            self, f"{d['telescope']['n_epochs']} visits per field, hours apart: "
            "a star stays put, Planet Nine creeps", cap, hold=False)
        self.wait(2.4)

        # 3. the whole prediction: ruled out, Rubin's, and what is left for space
        partition = stance["partition"]
        found, to_rubin, unique = (partition[k] for k in ("ground", "rubin", "space_only"))
        ground_pct, rubin_pct, space_pct = partition["whole_percent"]
        wide, x0, y0 = 11.6, -5.8, 1.6
        segs, cursor = [], x0
        for frac, col in ((found, P.RED), (to_rubin, P.PURPLE), (unique, P.TEAL)):
            seg = Rectangle(width=wide * frac, height=0.7, stroke_width=1, color=P.BG)
            seg.set_fill(col, opacity=0.8).move_to([cursor + wide * frac / 2, y0, 0])
            segs.append(seg)
            cursor += wide * frac
        title = layout.label("the prediction, weighed by orbit orientation", font_size=17, color=P.SUBTLE)
        title.next_to(segs[0], UP, buff=0.12).align_to(segs[0], LEFT)
        in_found = layout.label(f"ruled out from the ground  {ground_pct}%", font_size=20,
                                color=P.FG, weight="BOLD").move_to(segs[0])
        in_rubin = layout.label(f"{rubin_pct}%", font_size=20, color=P.FG,
                                weight="BOLD").move_to(segs[1])
        in_space = layout.label(f"{space_pct}%", font_size=20, color=P.BG,
                                weight="BOLD").move_to(segs[2])
        on_rubin = layout.label("Rubin will search", font_size=17, color=P.PURPLE,
                                weight="BOLD")
        on_rubin.next_to(segs[1], UP, buff=0.12).align_to(segs[2], RIGHT)
        zoom = Rectangle(width=8.0, height=0.6, color=P.TEAL, stroke_width=1.6)
        zoom.set_fill(P.TEAL, opacity=0.18).move_to([0, -0.9, 0])
        zoom_title = layout.label("sky only a space telescope can search", font_size=17,
                                  color=P.TEAL, weight="BOLD")
        zoom_title.next_to(zoom, UP, buff=0.12)
        rays = VGroup(
            Line(segs[2].get_corner(DOWN + LEFT), zoom.get_corner(UP + LEFT)),
            Line(segs[2].get_corner(DOWN + RIGHT), zoom.get_corner(UP + RIGHT)),
        ).set_stroke(P.TEAL, width=1.2, opacity=0.6)
        share = d["reference_share_of_unique"]
        done = Rectangle(width=8.0 * share, height=0.6, stroke_width=0)
        done.set_fill(P.TEAL, opacity=0.9).align_to(zoom, LEFT).set_y(zoom.get_y())
        in_done = layout.label(f"{100 * share:.0f}%", font_size=20, color=P.BG,
                               weight="BOLD").move_to(done)
        on_done = layout.label("one year of the reference campaign", font_size=17, color=P.FG)
        on_done.next_to(done, DOWN, buff=0.12).align_to(done, LEFT)
        rest = layout.label("still to search", font_size=17, color=P.TEAL, weight="BOLD")
        rest.move_to([0.5 * (done.get_right()[0] + zoom.get_right()[0]), zoom.get_y(), 0])

        self.play(FadeOut(VGroup(cal, months, key, *zone_bars.values())), FadeOut(cap),
                  FadeIn(title), GrowFromEdge(segs[0], LEFT), run_time=1.0)
        cap = layout.say(
            self, f"With oriented orbits, ground searches have ruled out {ground_pct}% "
            "of the prediction", hold=False)
        self.play(FadeIn(in_found), run_time=0.5)
        self.wait(1.2)
        cap = layout.say(self, f"Rubin's footprint holds another {rubin_pct}%", cap,
                         hold=False)
        self.play(GrowFromEdge(segs[1], LEFT), FadeIn(in_rubin), FadeIn(on_rubin),
                  run_time=0.8)
        self.wait(1.2)
        cap = layout.say(
            self, f"The last {space_pct}% is sky only a space telescope can search",
            cap, hold=False)
        self.play(GrowFromEdge(segs[2], LEFT), FadeIn(in_space), run_time=0.7)
        self.play(Create(rays), FadeIn(zoom), FadeIn(zoom_title), run_time=0.9)
        self.wait(1.0)
        cap = layout.say(
            self, f"One year of the reference campaign covers {100 * share:.0f}% of it", cap,
            hold=False)
        self.play(GrowFromEdge(done, LEFT), FadeIn(in_done), FadeIn(on_done), run_time=1.0)
        self.play(FadeIn(rest), run_time=0.5)
        self.wait(2.0)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Rubin will search most of what is left. The last {space_pct}% "
                  "needs a telescope in space.", settle=1.5)
