"""Finale -- how much of the prediction the searches have erased, where the
rest hides, and how much of it Rubin will settle.

CarvingTheSky puts one Brown & Batygin (2021) reference population on tonight's
sky and erases it survey by survey (ZTF, DES, Pan-STARRS1). WhereItHides shows
the survivors in distance and brightness and why they are far and faint.
WhatRubinTakes runs the Rubin/LSST baseline over the survivors and shows what it
leaves. The baseline reads ``anim.json -> preface -> finale``
(``crates/p9-anim-data/src/preface/finale.rs``). The final handoff reads the
oriented-prior partition from ``figures/space_strategy.json``, also used by
the space-telescope scenes that follow in space_strategy.py.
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
    GrowFromEdge,
    Indicate,
    Line,
    Rectangle,
    Scene,
    Transform,
    UpdateFromAlphaFunc,
    VGroup,
    VMobject,
    ManimColor,
    interpolate_color,
)

import p9_manim as P
from p9_manim import dataio, layout, ledger, orbits, sky
from p9_manim.plot import Plot

DOT_OPACITY = 0.85
# draw every SHOW-th orbit (all of them enter every quoted fraction)
SHOW = 2
SHORT = {"Pan-STARRS1": "PS1"}


def _finale():
    return dataio.section("preface")["finale"]


def _header(text):
    badge = layout.concept_badge("FINALE")
    title = layout.label(text, font_size=24, color=P.FG, weight="BOLD")
    title.to_edge(UP, buff=0.32)
    return VGroup(badge, title)


def _survival(orbits_, keys):
    s = np.ones(len(orbits_["ra"]))
    for k in keys:
        s *= 1.0 - np.asarray(orbits_[k])
    return s


def _carve(dots, before, after, flash=P.RED, run_time=2.6):
    """Flash each dot toward ``flash`` in proportion to the share of it this
    step removes, then dim it to its new surviving weight."""
    lost = np.where(before > 0, (before - after) / np.maximum(before, 1e-12), 0.0)
    teal, hot = ManimColor(P.TEAL), ManimColor(flash)

    def update(group, alpha):
        red = min(alpha / 0.45, 1.0)
        fade = max((alpha - 0.45) / 0.55, 0.0)
        for d, f, b, a in zip(group, lost, before, after):
            peak = interpolate_color(teal, hot, f * red)
            d.set_fill(interpolate_color(peak, teal, fade),
                       opacity=DOT_OPACITY * (b + (a - b) * fade))

    return UpdateFromAlphaFunc(dots, update, run_time=run_time)


class _Gauge(VGroup):
    """A horizontal 'share of the prediction' bar filled left to right."""

    def __init__(self, title, width=7.6, height=0.34, centre=(0.9, 2.62, 0)):
        super().__init__()
        self.w, self.h = width, height
        self.track = Rectangle(width=width, height=height, color=P.MUTED, stroke_width=1.2)
        self.track.set_fill(P.TEAL, opacity=0.12).move_to(centre)
        self.title = layout.label(title, font_size=17, color=P.FG)
        self.title.next_to(self.track, LEFT, buff=0.2)
        self.add(self.track, self.title)
        self.filled = 0.0
        self.readout = None

    def x(self, frac):
        return self.track.get_left()[0] + self.w * frac

    def segment(self, frac, color, opacity=0.75):
        seg = Rectangle(width=max(self.w * frac, 1e-3), height=self.h, stroke_width=0)
        seg.set_fill(color, opacity=opacity)
        seg.move_to([self.x(self.filled) + self.w * frac / 2, self.track.get_center()[1], 0])
        self.filled += frac
        return seg

    def seg_label(self, seg, text, color):
        lab = layout.label(text, font_size=16, color=color, weight="BOLD")
        if lab.width + 0.1 < seg.width:
            return lab.move_to(seg)
        return lab.next_to(seg, DOWN, buff=0.05)

    def value(self, text, color=P.FG):
        lab = layout.label(text, font_size=20, color=color, weight="BOLD")
        return lab.next_to(self.track, RIGHT, buff=0.2)


def _survivor_map(d, width=12.0):
    m = sky.SkyMap(width=width, dec_range=(-60, 60), centre=(0.0, 0.05, 0.0))
    ecl, gal = m.reference_curves()
    s = dataio.section("sky")
    e_ra, e_dec = min(s["ecliptic"], key=lambda p: abs(p[0] - 20.0))
    g_ra, g_dec = min(s["galactic_plane"], key=lambda p: abs(p[0] - 330.0) + abs(p[1] - 40.0))
    tags = VGroup(
        layout.label("ecliptic", font_size=16, color=P.ORANGE).next_to(m.p(e_ra, e_dec), DOWN,
                                                                       buff=0.12),
        layout.label("Milky Way", font_size=16, color=P.PURPLE).next_to(m.p(g_ra, g_dec), RIGHT,
                                                                        buff=0.12),
    )
    o = d["orbits"]
    dots = VGroup(*[Dot(m.p(ra, dec), radius=0.026, color=P.TEAL).set_opacity(DOT_OPACITY)
                    for ra, dec in zip(o["ra"][::SHOW], o["dec"][::SHOW])])
    return m, VGroup(ecl, gal, tags), dots


class CarvingTheSky(Scene):
    """The prediction on tonight's sky, erased survey by survey."""

    def construct(self):
        d = _finale()
        o = d["orbits"]
        self.add(_header("Unweighted baseline: through PS1 2024"))

        m, refs, dots = _survivor_map(d)
        gauge = _Gauge("ruled out")
        value = gauge.value("0%")
        self.play(FadeIn(m), Create(refs), run_time=0.9)
        self.play(FadeIn(dots, lag_ratio=0.0005), run_time=1.4)
        cap = layout.say(
            self, "Each dot is one predicted orbit, placed where the planet would be tonight",
            hold=False)
        self.play(FadeIn(gauge), FadeIn(value), run_time=0.6)
        self.wait(1.4)

        keys, before, foot = [], np.ones(len(dots)), None
        for sv in d["surveys"]:
            keys.append(sv["key"])
            after = _survival(o, keys)[::SHOW]
            if sv["key"] == "p_des":
                new_foot = VGroup(*[m.box(ra - 1, ra + 1, dec - 1, dec + 1,
                                          color=P.PURPLE,
                                          opacity=0.16, stroke_width=0)
                                    for ra, dec in d["des_cells"] if dec > -61])
                text = (f"DES ({sv['year']}): {sv['area_deg2']:.0f} deg² of southern sky "
                        f"to r {sv['depth_r']:.1f}. Deep, but narrow.")
            else:
                new_foot = m.dec_band(sv["dec_min"], 90, color=P.PURPLE, opacity=0.08,
                                      stroke_width=1.2)
                text = (f"{sv['name']} ({sv['year']}): everything north of "
                        f"{sv['dec_min']:.0f}°, down to V {sv['depth_v']:.1f}")
            share = sv["cumulative"] - gauge.filled
            seg = gauge.segment(share, P.RED, opacity=0.35 + 0.2 * len(keys))
            seg_lab = gauge.seg_label(seg, SHORT.get(sv["name"], sv["name"]), P.FG)
            new_value = gauge.value(f"{100 * sv['cumulative']:.0f}%", P.RED)
            cap = layout.say(self, text, cap, hold=False)
            swap = [FadeIn(new_foot)] + ([FadeOut(foot)] if foot is not None else [])
            self.play(*swap, run_time=0.7)
            self.play(_carve(dots, before, after), GrowFromEdge(seg, LEFT),
                      Transform(value, new_value), run_time=2.4)
            self.play(FadeIn(seg_lab), run_time=0.3)
            self.wait(0.9)
            before, foot = after, new_foot

        published = ledger.entry("p9-2024-panstarrs")["result"]["published"]
        tick = Line(UP * 0.28, DOWN * 0.28, color=P.FG, stroke_width=2.5)
        tick.move_to([gauge.x(published), gauge.track.get_center()[1], 0])
        tick_lab = layout.label(f"paper: {100 * published:.0f}%", font_size=16, color=P.FG)
        tick_lab.next_to(tick, UP, buff=0.05)
        cap = layout.say(
            self, f"Through PS1 2024: model {100 * d['surveys'][-1]['cumulative']:.0f}%; "
            f"paper {100 * published:.0f}%", cap, hold=False)
        self.play(FadeOut(foot), Create(tick), FadeIn(tick_lab), run_time=0.8)
        self.wait(1.6)

        cap = layout.say(
            self, f"This baseline leaves {100 * d['hiding']['remaining']:.0f}%, "
            "under the three-survey model", cap, hold=False)
        self.play(Indicate(dots, color=P.TEAL, scale_factor=1.02), run_time=1.2)
        self.wait(1.2)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Through PS1 2024, the unweighted baseline excludes "
                  f"{100 * d['surveys'][-1]['cumulative']:.0f}%.", settle=1.0)


def _stack(items, buff=0.1):
    """Left-aligned rows of (text, font size, colour, weight)."""
    g = VGroup(*[layout.label(t, font_size=s, color=c, weight=w) for t, s, c, w in items])
    return g.arrange(DOWN, buff=buff, aligned_edge=LEFT)


class WhereItHides(Scene):
    """The survivors in distance and brightness, and why they are far and faint."""

    def construct(self):
        d = _finale()
        o, h = d["orbits"], d["hiding"]
        self.add(_header("Where it could still hide: far and faint"))

        # 1. the prediction in distance x brightness, carved by the searches
        d_lo, d_hi, v_lo, v_hi = 100, 1100, 16, 25
        pl = Plot([d_lo, d_hi], [v_hi, v_lo], range(d_lo, d_hi + 1, 200), range(v_lo, v_hi, 2),
                  "distance from the Sun today (AU)", "brightness V  (fainter ↓)", width=6.8,
                  height=4.2, centre=(-1.9, 0.5))
        dist, v = np.asarray(o["dist"])[::SHOW], np.asarray(o["v"])[::SHOW]
        keep = (dist >= d_lo) & (dist <= d_hi) & (v >= v_lo) & (v <= v_hi)
        dots = VGroup(*[Dot(pl.p(x, y), radius=0.022, color=P.TEAL).set_opacity(DOT_OPACITY)
                        for x, y in zip(dist[keep], v[keep])])
        self.play(FadeIn(pl), run_time=0.8)
        self.play(FadeIn(dots, lag_ratio=0.0005), run_time=1.3)
        cap = layout.say(self, "The same orbits by distance and brightness: farther means "
                         "fainter", hold=False)
        self.wait(1.6)

        limits = VGroup()
        for sv in d["surveys"]:
            depth = sv.get("depth_v")
            if depth is None:
                continue
            ln = pl.hline(depth, P.RED, stroke_width=2)
            lab = layout.label(f"{sv['name']} limit V {depth:.1f}", font_size=17, color=P.RED,
                               weight="BOLD")
            lab.next_to(pl.p(d_hi, depth), UP, buff=0.07).align_to(pl.p(d_hi, depth), RIGHT)
            limits.add(VGroup(ln, lab))
        survive = _survival(o, [s["key"] for s in d["surveys"]])[::SHOW][keep]
        cap = layout.say(self, "Each search erased what was brighter than its limit, in its "
                         "own sky", cap, hold=False)
        self.play(Create(limits), run_time=0.9)
        self.play(_carve(dots, np.ones(len(dots)), survive), run_time=2.4)
        self.wait(1.2)

        # 2. familiar anchors for the typical survivor
        vm, dm = h["v_median_survivors"], h["dist_median_survivors"]
        vline = pl.vline(dm, P.TEAL, stroke_width=2.5)
        hline = pl.hline(vm, P.TEAL, stroke_width=2.5)
        faint = _stack([
            ("typical survivor", 18, P.TEAL, "BOLD"),
            (f"V {vm:.1f}", 26, P.FG, "BOLD"),
            (f"{h['fainter_than_pluto']:,.0f}× fainter than Pluto", 17, P.FG, "NORMAL"),
            (f"(Pluto: V {h['pluto_v']:.1f})", 16, P.SUBTLE, "NORMAL"),
        ])
        far = _stack([
            (f"{dm:.0f} AU", 26, P.FG, "BOLD"),
            (f"{h['times_neptune']:.0f}× Neptune's distance", 17, P.FG, "NORMAL"),
            (f"(Neptune: {h['neptune_au']:.0f} AU)", 16, P.SUBTLE, "NORMAL"),
        ])
        panel = VGroup(faint, far).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        panel.move_to([4.5, 0.6, 0])
        cap = layout.say(self, "Half of the surviving probability is fainter and farther than "
                         "these lines", cap, hold=False)
        self.play(Create(hline), FadeIn(faint), run_time=0.9)
        self.play(Create(vline), FadeIn(far), run_time=0.9)
        self.wait(2.2)

        # 3. why far: Kepler's clock on the 2021 best-fit orbit
        c = d["orbit_clock"]
        scale = 5.2 / (c["q"] + c["big_q"])
        sun_at = np.array([-1.1, 0.2, 0.0])
        pts = np.array(c["points"]) * scale + sun_at[:2]
        ell = VMobject(color=P.BLUE, stroke_width=2.2)
        ell.set_points_smoothly([[x, y, 0] for x, y in np.vstack([pts, pts[:1]])])
        sun = orbits.sun(radius=0.12).move_to(sun_at)
        ring = Circle(radius=c["a"] * scale, color=P.SUBTLE, stroke_width=1.4)
        ring.move_to(sun).set_stroke(opacity=0.8)
        ring_lab = layout.label(f"mean distance, {c['a']:.0f} AU", font_size=16, color=P.SUBTLE)
        ring_lab.next_to(ring, UP, buff=0.08)
        nep = Circle(radius=h["neptune_au"] * scale, color=P.FG, stroke_width=1.4).move_to(sun)
        nep_lab = layout.label("Neptune's orbit", font_size=16, color=P.FG)
        nep_lab.move_to(sun_at + np.array([0.3, -1.0, 0.0]))
        nep_lead = Line(nep.get_bottom() + DOWN * 0.04, nep_lab.get_top() + UP * 0.06
                        + LEFT * 0.3, color=P.FG, stroke_width=1.4)
        r = np.hypot(*(np.array(c["points"]).T))
        beyond = r > c["a"]
        ticks = VGroup(*[Dot([x, y, 0], radius=0.07, color=P.TEAL if b else P.SUBTLE)
                         for (x, y), b in zip(pts, beyond)])
        outer = VGroup(*[t for t, b in zip(ticks, beyond) if b])
        peri = _stack([(f"perihelion {c['q']:.0f} AU", 16, P.FG, "NORMAL"),
                       (f"V {c['v_peri']:.1f}", 16, P.FG, "NORMAL")], buff=0.06)
        peri.next_to(ring, RIGHT, buff=0.15)
        aph = _stack([(f"aphelion {c['big_q']:.0f} AU", 16, P.FG, "NORMAL"),
                      (f"V {c['v_aph']:.1f}", 16, P.FG, "NORMAL")], buff=0.06)
        aph.next_to([*pts[len(pts) // 2], 0], LEFT, buff=0.2)
        self.play(FadeOut(VGroup(pl, dots, limits, vline, hline, panel)), FadeOut(cap),
                  Create(ell), FadeIn(sun), Create(nep), FadeIn(nep_lab), Create(nep_lead),
                  run_time=1.0)
        cap = layout.say(
            self, f"The best-fit orbit, one dot every {c['period_yr'] / len(pts):.0f} years: "
            "it crawls where it is far", hold=False)
        self.play(FadeIn(ticks, lag_ratio=0.15), FadeIn(peri), FadeIn(aph), run_time=2.0)
        self.wait(1.2)
        cap = layout.say(
            self, f"It spends {100 * c['time_beyond_a']:.0f}% of each orbit beyond its mean "
            "distance", cap, hold=False)
        self.play(Create(ring), FadeIn(ring_lab), run_time=0.8)
        self.play(Indicate(outer, color=P.TEAL, scale_factor=1.3), run_time=1.0)
        self.wait(1.0)

        bars = VGroup()
        shares = [("all predicted orbits", h["beyond_a_share_prior"], P.SUBTLE),
                  ("the survivors", h["beyond_a_share_survivors"], P.TEAL)]
        head = _stack([("now beyond their", 17, P.FG, "NORMAL"),
                       ("own mean distance", 17, P.FG, "NORMAL")], buff=0.06)
        fills = []
        for name, frac, col in shares:
            track = Rectangle(width=2.4, height=0.3, color=P.MUTED, stroke_width=1)
            fill = Rectangle(width=2.4 * frac, height=0.3, stroke_width=0)
            fill.set_fill(col, opacity=0.8).align_to(track, LEFT)
            val = layout.label(f"{100 * frac:.0f}%", font_size=18, color=col, weight="BOLD")
            val.next_to(track, RIGHT, buff=0.1)
            lab = layout.label(name, font_size=16, color=P.FG).next_to(track, UP, buff=0.07)
            lab.align_to(track, LEFT)
            bars.add(VGroup(lab, track, fill, val))
            fills.append(fill)
        bars.arrange(DOWN, buff=0.28, aligned_edge=LEFT)
        box = VGroup(head, bars).arrange(DOWN, buff=0.25, aligned_edge=LEFT)
        box.move_to([5.1, -0.9, 0])
        cap = layout.say(self, "The searches caught the near ones first, so the survivors are "
                         "farther still", cap, hold=False)
        self.play(FadeIn(head), run_time=0.4)
        for row, fill in zip(bars, fills):
            self.play(FadeIn(VGroup(row[0], row[1], row[3])), GrowFromEdge(fill, LEFT),
                      run_time=0.8)
        self.wait(1.8)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"What survives is far and faint: about {round(dm, -1):.0f} AU away, "
                  f"near V {vm:.0f}.", settle=1.0)


class WhatRubinTakes(Scene):
    """The Rubin/LSST baseline run over the survivors, and what it leaves."""

    def construct(self):
        d = _finale()
        o, rb = d["orbits"], d["rubin"]
        self.add(_header("From the baseline to the space-search plan"))

        m, refs, dots = _survivor_map(d)
        survive = _survival(o, [s["key"] for s in d["surveys"]])[::SHOW]
        for dot, s in zip(dots, survive):
            dot.set_opacity(DOT_OPACITY * s)
        gauge = _Gauge("the prediction")
        excluded = gauge.segment(d["surveys"][-1]["cumulative"], P.RED, opacity=0.8)
        ex_lab = gauge.seg_label(excluded, "ruled out", P.FG)
        self.play(FadeIn(m), Create(refs), FadeIn(dots), run_time=1.0)
        self.play(FadeIn(gauge), GrowFromEdge(excluded, LEFT), FadeIn(ex_lab), run_time=0.9)
        cap = layout.say(
            self, f"Under the three-survey model, {100 * d['hiding']['remaining']:.0f}% "
            "survives the baseline searches", hold=False)
        self.wait(2.6)

        foot = m.dec_band(rb["dec_min"], rb["dec_max"], color=P.PURPLE, opacity=0.12,
                          stroke_width=1.6)
        edge = layout.label(f"Rubin's northern limit, {rb['dec_max']:+.0f}°", font_size=16,
                            color=P.PURPLE, weight="BOLD")
        edge.add_background_rectangle(color=P.BG, opacity=0.85, buff=0.04)
        edge.next_to(m.p(235, rb["dec_max"]), UP, buff=0.06)
        cap = layout.say(
            self, f"Rubin: ten years south of {rb['dec_max']:+.0f}°, to r {rb['depth_r']:.1f}, "
            f"skipping the Milky Way (|b| < {rb['gal_b_min']:.0f}°)", cap, hold=False)
        self.play(GrowFromEdge(foot, DOWN), run_time=1.2)
        self.play(FadeIn(edge), run_time=0.4)
        self.wait(2.4)

        after = survive * (1.0 - np.asarray(o["p_rubin"])[::SHOW])
        seg = gauge.segment(rb["of_prediction"], P.PURPLE, opacity=0.8)
        seg_lab = gauge.seg_label(seg, "Rubin", P.FG)
        left = gauge.value(f"{100 * rb['left_after']:.0f}% left", P.TEAL)
        cap = layout.say(
            self, f"It should find the planet on {100 * rb['of_survivors']:.0f}% of the "
            "surviving orbits", cap, hold=False)
        self.play(_carve(dots, survive, after, flash=P.PURPLE), GrowFromEdge(seg, LEFT),
                  run_time=3.0)
        self.play(FadeIn(seg_lab), FadeIn(left), run_time=0.5)
        self.wait(1.8)

        north = m.dec_band(rb["dec_max"], 90, color=P.TEAL, opacity=0.14, stroke_width=1.6)
        cap = layout.say(
            self, f"Main survey only: {100 * rb['left_after']:.0f}% of the original population "
            "remains. No northern spur.", cap, hold=False)
        self.play(FadeOut(foot), FadeIn(north), refs[1].animate.set_stroke(opacity=1.0),
                  run_time=1.0)
        self.play(Indicate(left, color=P.TEAL, scale_factor=1.15), run_time=0.9)
        self.wait(2.4)
        self.play(FadeOut(cap), run_time=0.3)

        # The next scenes use the oriented, crowding-weighted prior and concede
        # Rubin's northern spur too. Do not relabel the baseline dots with it.
        part = dataio.space_strategy()["policies"][2]["partition"]
        whole = part["whole_percent"]
        bar, labels = VGroup(), VGroup()
        cursor, width = -5.8, 11.6
        for key, pct, name, colour in zip(
                ("ground", "rubin", "space_only"), whole,
                ("ground", "Rubin", "space only"), (P.RED, P.PURPLE, P.TEAL)):
            segment = Rectangle(width=width * part[key], height=0.65, stroke_width=1, color=P.BG)
            segment.set_fill(colour, opacity=0.8).move_to([cursor + width * part[key] / 2, 0.6, 0])
            bar.add(segment)
            labels.add(layout.label(f"{pct}%", font_size=20, weight="BOLD").move_to(segment))
            labels.add(layout.label(name, font_size=16, color=colour).next_to(segment, DOWN, buff=0.18))
            cursor += width * part[key]
        note = VGroup(
            layout.label("The space plan weighs each orbit by how it could be oriented,",
                         font_size=18, color=P.SUBTLE),
            layout.label("allows for crowded star fields, and counts Rubin's northern spur",
                         font_size=18, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.16).move_to([0, 1.8, 0])
        self.play(FadeOut(VGroup(m, refs, dots, gauge, excluded, ex_lab, edge, seg, seg_lab,
                                 left, north)), FadeIn(note), run_time=0.7)
        self.play(GrowFromEdge(bar, LEFT), FadeIn(labels), run_time=1.4)
        layout.show_takeaway(
            self, f"The space plan uses {whole[0]}% ground, {whole[1]}% Rubin, "
                  f"and {whole[2]}% space only.", settle=1.0)
