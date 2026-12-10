"""Rice & Laughlin (2020) -- a targeted TESS shift-stacking search for Planet
Nine and distant TNOs in the galactic plane.

TESS pixels are 21 arcsec wide and a sector lasts 27 days, so what a
shift-stack can find is set by how many pixels a body crosses: nearby objects
race across dozens, Planet Nine crawls across a handful. The pipeline tries
every shift vector in a grid of on-sky rates, recovers three TNOs along known
paths (two also blindly), and
finds that blind recovery is reliable only for V < 21 within 150 AU.
Reproduced in p9-2020-tess-shiftstack: the drift, trial-track grid and depth
curves are the crate's own (anim.json -> papers -> p9-2020-tess-shiftstack).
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
    Line,
    Rectangle,
    Scene,
    SurroundingRectangle,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper

CRATE = "p9-2020-tess-shiftstack"

# Schematic star positions in the pixel patch, as fractions of its width and
# height (kept off the middle row the mover crosses). Not data.
STARS = [(0.08, 0.82), (0.22, 0.2), (0.37, 0.9), (0.52, 0.3), (0.63, 0.75), (0.78, 0.15),
         (0.9, 0.85), (0.3, 0.7), (0.7, 0.3), (0.95, 0.25)]
ROWS = 7


def _readout(title, value, note, colour):
    """A boxed number with a readable title and comparison."""
    rows = [layout.label(title, font_size=17, color=P.FG),
            layout.label(value, font_size=28, color=colour, weight="BOLD"),
            layout.label(note, font_size=16, color=P.SUBTLE)]
    g = VGroup(*rows).arrange(DOWN, buff=0.1)
    box = SurroundingRectangle(g, color=colour, buff=0.18, corner_radius=0.08)
    box.set_fill(colour, opacity=0.06)
    return VGroup(box, g)


def pixel_patch(columns, cell):
    """A patch of detector pixels, ``columns`` wide and ROWS high."""
    width, height = columns * cell, ROWS * cell
    back = Rectangle(width=width, height=height, stroke_width=1.2, color=P.MUTED)
    back.set_fill("#16171f", 1.0)
    lines = VGroup()
    for k in range(1, columns):
        x = -width / 2 + k * cell
        lines.add(Line([x, -height / 2, 0], [x, height / 2, 0]))
    for k in range(1, ROWS):
        y = -height / 2 + k * cell
        lines.add(Line([-width / 2, y, 0], [width / 2, y, 0]))
    lines.set_stroke(P.MUTED, width=0.7, opacity=0.6)
    stars = VGroup(*[Dot([(fx - 0.5) * width, (fy - 0.5) * height, 0], radius=0.05, color=P.FG)
                     for fx, fy in STARS])
    return VGroup(back, lines, stars)


class TessShiftstack2020(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        p9 = d["p9"]
        dist = np.array(d["distance_au"])
        drift = np.array(d["drift_px_per_sector"])
        rate = np.array(d["rate_arcsec_per_day"])
        blind_au = d["published_blind_distance_au"]
        blind_v = d["published_blind_limit_v"]
        self.add(paper.scene_header(CRATE))

        # 1. how far a body crawls across TESS pixels in one sector
        near = float(np.interp(blind_au, dist, drift))
        columns = int(np.ceil(near)) + 3
        w = 12.0 / columns
        patch = pixel_patch(columns, w).move_to(UP * 0.55)
        x0, y0 = patch.get_left()[0], patch.get_center()[1]
        patch_lab = layout.label(
            f"TESS pixels, {d['pixel_scale_arcsec']:.0f} arcsec each", font_size=17,
            color=P.SUBTLE)
        patch_lab.next_to(patch, UP, buff=0.15).align_to(patch, LEFT)
        t = ValueTracker(float(blind_au))

        def track():
            n = float(np.interp(t.get_value(), dist, drift))
            bar = Line([x0, y0, 0], [x0 + n * w, y0, 0], color=P.BLUE, stroke_width=9)
            return VGroup(bar, Dot([x0 + n * w, y0, 0], radius=0.1, color=P.BLUE))

        mover = always_redraw(track)
        tag = always_redraw(lambda: layout.label(
            f"{t.get_value():.0f} AU away: crosses "
            f"{np.interp(t.get_value(), dist, drift):.0f} pixels in a "
            f"{d['sector_days']:.0f}-day sector",
            font_size=20, color=P.FG).next_to(patch, DOWN, buff=0.3))
        near_mark = Line([x0 + near * w, patch.get_bottom()[1], 0],
                         [x0 + near * w, patch.get_top()[1], 0], color=P.GREEN, stroke_width=3)
        near_lab = layout.label(f"{blind_au:.0f} AU: {near:.0f} pixels", font_size=17,
                                color=P.GREEN)
        near_lab.next_to(near_mark, UP, buff=0.15).align_to(near_mark, RIGHT)
        self.play(FadeIn(patch), FadeIn(patch_lab), run_time=0.6)
        self.play(FadeIn(mover), FadeIn(tag), Create(near_mark), FadeIn(near_lab), run_time=0.8)
        cap = layout.say(self, "The farther the body, the slower it crawls across the image.",
                         hold=False)
        self.play(t.animate.set_value(p9["perihelion_au"]), run_time=3.0)
        self.play(t.animate.set_value(p9["aphelion_au"]), run_time=1.5)
        lo = np.interp(p9["aphelion_au"], dist, drift)
        hi = np.interp(p9["perihelion_au"], dist, drift)
        zone = Rectangle(width=(hi - lo) * w, height=patch.height, stroke_width=0)
        zone.set_fill(P.BLUE, 0.25).move_to([x0 + 0.5 * (lo + hi) * w, y0, 0])
        zone_lab = layout.label(
            f"Planet Nine at {p9['perihelion_au']:.0f}-{p9['aphelion_au']:.0f} AU: "
            f"{lo:.0f}-{hi:.0f} pixels", font_size=18, color=P.BLUE)
        zone_lab.next_to(patch, DOWN, buff=0.85)
        self.play(FadeIn(zone), FadeIn(zone_lab), run_time=0.6)
        cap = layout.say(
            self, f"Planet Nine would cross only {lo:.0f}-{hi:.0f} pixels in a whole sector.",
            cap)
        self.play(FadeOut(VGroup(patch, patch_lab, zone, zone_lab, near_mark, near_lab, mover,
                                 tag, cap)), run_time=0.4)

        # 2. the trial tracks: a grid of on-sky velocities, sized to hold the
        # fastest body the search covers
        r_max = d["rate_range_arcsec_per_day"]
        n_side = int(round(np.sqrt(d["trial_tracks"])))
        half = 2.2
        s = half / r_max
        centre = np.array([-2.4, 0.45, 0])
        frame = Rectangle(width=2 * half, height=2 * half, color=P.PURPLE, stroke_width=1.6)
        frame.move_to(centre)
        grid = VGroup()
        for k in range(1, n_side):
            u = -half + 2 * half * k / n_side
            grid.add(Line(centre + [u, -half, 0], centre + [u, half, 0]),
                     Line(centre + [-half, u, 0], centre + [half, u, 0]))
        grid.set_stroke(P.PURPLE, width=0.6, opacity=0.45)
        ax_x = layout.label("east-west speed on the sky", font_size=16, color=P.SUBTLE)
        ax_x.next_to(frame, DOWN, buff=0.12)
        ax_y = layout.label("north-south speed", font_size=16, color=P.SUBTLE).rotate(np.pi / 2)
        ax_y.next_to(frame, LEFT, buff=0.12)
        star = Dot(centre, radius=0.07, color=P.FG)
        self.play(Create(frame), FadeIn(ax_x), FadeIn(ax_y), FadeIn(star), run_time=0.6)
        self.play(Create(grid, lag_ratio=0.02), run_time=1.4)
        cap = layout.say(self, f"Each axis spans ±{r_max:.0f} arcsec/day of trial motion.")

        def ring(au, col, width=2.5):
            r = float(np.interp(au, dist, rate)) * s
            return Circle(radius=r, color=col, stroke_width=width).move_to(centre)

        r70 = ring(dist[0], P.GREEN)
        r150 = ring(blind_au, P.GREEN)
        r_in, r_out = ring(p9["perihelion_au"], P.BLUE), ring(p9["aphelion_au"], P.BLUE)
        keys = VGroup(
            layout.label(f"{dist[0]:.0f} AU: {rate[0]:.0f} arcsec/day", font_size=18,
                         color=P.GREEN),
            layout.label(f"{blind_au:.0f} AU: {np.interp(blind_au, dist, rate):.0f} arcsec/day",
                         font_size=18, color=P.GREEN),
            layout.label(f"Planet Nine: {np.interp(p9['aphelion_au'], dist, rate):.0f}-"
                         f"{np.interp(p9['perihelion_au'], dist, rate):.0f} arcsec/day",
                         font_size=18, color=P.BLUE),
            layout.label("stars: no motion", font_size=18, color=P.FG),
        ).arrange(DOWN, buff=0.24, aligned_edge=LEFT)
        keys.move_to([3.0, 1.55, 0]).align_to(np.array([1.0, 0, 0]), LEFT)
        for circle, key in zip((r70, r150, VGroup(r_in, r_out)), keys):
            self.play(Create(circle), FadeIn(key), run_time=0.6)
        self.play(FadeIn(keys[3]), run_time=0.3)
        tracks = _readout("trial tracks per sector", f"{d['trial_tracks']:.0f}",
                          f"paper's own grid: {d['published_trial_tracks']:.0f}", P.PURPLE)
        tracks.next_to(keys, DOWN, buff=0.45).align_to(keys, LEFT)
        self.play(FadeIn(tracks), run_time=0.5)
        cap = layout.say(
            self, f"The grid retains at least {100*d['snr_tolerance']:.0f}% of matched signal-to-noise.", cap)
        self.play(FadeOut(VGroup(frame, grid, ax_x, ax_y, r70, r150, r_in, r_out, star, keys,
                                 tracks, cap)), run_time=0.4)

        # 3. bright enough, but outside the blind pipeline's range
        v = np.array(d["v_p9"])
        plot = Plot([20, 800], [23.5, 12.0], [100, 200, 300, 400, 500, 600, 700, 800],
                    [22, 20, 18, 16, 14, 12], "distance from Earth (AU)",
                    "V magnitude (brighter upward)", centre=(0.35, 0.45), height=4.3)
        ok = plot.band(d["search_distance_au"][0], blind_au, blind_v, 12.0, P.GREEN,
                       opacity=0.18)
        ok_lab = layout.label("paper: blind search\nreliable in here", font_size=17,
                              color=P.GREEN, line_spacing=0.9)
        ok_lab.next_to(plot.p(blind_au, 12.9), RIGHT, buff=0.15)
        curve = plot.curve(dist, v, P.BLUE)
        curve_lab = layout.label(f"Planet Nine ({p9['mass_earth']:.1f} Earth masses)",
                                 font_size=17, color=P.BLUE)
        curve_lab.next_to(plot.p(475, 18.2), RIGHT, buff=0.1)
        depth = plot.hline(d["depth_one_sector"], P.PURPLE)
        depth_lab = layout.label(f"one sector reaches V = {d['depth_one_sector']:.1f}",
                                 font_size=17, color=P.PURPLE)
        depth_lab.next_to(plot.p(165, d["depth_one_sector"]), DOWN + RIGHT, buff=0.1)
        tnos = VGroup(layout.label("paper's recovery tests:", font_size=17, color=P.GREEN),
                      *[layout.label(
                          f"{o['name']}: {o['published_distance_au']:.1f} AU\n"
                          + ("blind recovery" if o['published_blind_recovered'] else "known path only"),
                          font_size=16,
                                     color=P.GREEN) for o in d["tnos"]])
        tno_points = VGroup(*[Dot(plot.p(o['published_distance_au'], o['v_mag']),
                                 radius=0.065, color=P.GREEN) for o in d['tnos']])
        tnos.arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        tnos.next_to(plot.p(800, 12.3), DOWN + LEFT, buff=0.0)
        self.play(FadeIn(plot), Create(curve), FadeIn(curve_lab), Create(depth),
                  FadeIn(depth_lab), run_time=1.4)
        self.play(FadeIn(ok), FadeIn(ok_lab), FadeIn(tnos, lag_ratio=0.2),
                  FadeIn(tno_points), run_time=1.0)
        cap = layout.say(
            self, f"Blind, the pipeline is reliable only for V < {blind_v:.0f} "
            f"within {blind_au:.0f} AU.")

        zone = plot.band(p9["perihelion_au"], p9["aphelion_au"], 23.5, 12.0, P.BLUE,
                         opacity=0.14)
        zone_lab2 = layout.label("its orbit", font_size=17, color=P.BLUE)
        zone_lab2.next_to(plot.p(0.5 * (p9["perihelion_au"] + p9["aphelion_au"]), 12.0), DOWN,
                          buff=0.12)
        x = ValueTracker(float(dist[0]))
        planet = always_redraw(lambda: Dot(
            plot.p(x.get_value(), float(np.interp(x.get_value(), dist, v))), radius=0.09,
            color=P.GREEN if x.get_value() <= blind_au else P.BLUE))
        self.play(FadeIn(planet), run_time=0.3)
        self.play(x.animate.set_value(p9["a_au"]), FadeIn(zone), FadeIn(zone_lab2),
                  run_time=2.4)
        cap = layout.say(
            self, f"Planet Nine at V = {p9['v_perihelion']:.1f}-{p9['v_aphelion']:.1f} "
            "is bright enough, but too far and too slow.", cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Bright enough for TESS, but beyond the {blind_au:.0f} AU "
            "its blind search trusts.", settle=1.0)
