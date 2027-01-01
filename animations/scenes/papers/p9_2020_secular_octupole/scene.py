"""Köhne & Batygin (2020) -- retrograde Jupiter Trojans and high-inclination TNOs.

Asteroid 514107 Ka'epaoka'awela shares Jupiter's orbit but travels it
backwards. The paper's experiment S1 runs 6200 clones of it back 100 Myr with
the four giant planets and no Planet Nine. The crate (p9-2020-secular-octupole)
reruns S1 with fewer clones; this scene shows 4 x 25 clones at 1 Myr at the
paper's 100-day step and at 25 days, and the 10 kyr spread at both steps
(anim.json -> papers -> p9-2020-secular-octupole). The paper states Fig. 1 in
words, so its values here are the crate's ink-fraction readings of that
figure, labelled as such.
"""
import numpy as np
from manim import (DOWN, LEFT, RIGHT, UP, Create, Dot, FadeIn, FadeOut, GrowFromEdge,
                   Indicate, Line, Rectangle, Scene, ValueTracker, VGroup, always_redraw,
                   linear)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper
from p9_manim.plot import Plot

CRATE = "p9-2020-secular-octupole"
A_RANGE = (1.5, 300)


def snapshot(run, time_yr):
    return next(s for s in run["snapshots"] if s["time_yr"] == time_yr)


def panel(centre, title, band):
    pl = Plot(A_RANGE, (0, 180), [2, 5, 20, 100], [0, 45, 90, 135, 180],
              "orbit size (AU)", "tilt (degrees)", x_log=True, width=4.4, height=3.0,
              centre=centre)
    shade = pl.band(A_RANGE[0], A_RANGE[1], band[0], band[1], P.ORANGE, opacity=0.22)
    head = layout.label(title, font_size=18).move_to([centre[0], centre[1] + 1.8, 0])
    return VGroup(pl, shade, head), pl


def clone_cloud(pl, trojan, snap):
    """Dots starting on the Trojan's orbit and the moves to `snap`."""
    dots = VGroup()
    moves = []
    for o in snap["orbits"]:
        dot = Dot(pl.p(trojan["a_au"], trojan["i_deg"]), radius=0.035, color=P.GREEN)
        dots.add(dot)
        moves.append(dot.animate.move_to(pl.p(min(max(o["a"], A_RANGE[0]), A_RANGE[1]), o["i"])))
    return dots, moves


class SecularOctupole2020(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        tro = d["trojan"]
        jupiter = dataio.body("Jupiter")
        self.add(paper.scene_header(CRATE))

        # 1. a Trojan going the wrong way round
        scale = 2.3 / jupiter["a_au"]
        lift = UP * 0.2 + LEFT * 0.4
        sun = orbits.sun(radius=0.13)
        jup_orbit = orbits.ellipse_orbit(jupiter["a_au"] * scale, jupiter["e"], color=P.FG,
                                         stroke_width=2.5, varpi=0.3)
        tro_orbit = orbits.ellipse_orbit(tro["a_au"] * scale, tro["e"], color=P.GREEN,
                                         stroke_width=2.5, varpi=np.deg2rad(200))
        VGroup(sun, jup_orbit, tro_orbit).shift(lift)
        phase = ValueTracker(0.0)

        def body(a_au, e, varpi, sign, m0, color, r):
            def build():
                nu = orbits.nu_from_mean_anomaly(e, m0 + sign * phase.get_value())
                return Dot(orbits.orbit_point(a_au * scale, e, nu, varpi) + lift,
                           radius=r, color=color).set_z_index(4)
            return always_redraw(build)

        jup = body(jupiter["a_au"], jupiter["e"], 0.3, 1.0, 0.0, P.FG, 0.13)
        kae = body(tro["a_au"], tro["e"], np.deg2rad(200), -1.0, 2.2, P.GREEN, 0.09)
        jl = VGroup(
            layout.label("Jupiter", font_size=20, color=P.FG, weight="BOLD"),
            layout.label(f"a = {jupiter['a_au']:.1f} AU", font_size=18, color=P.FG),
            layout.label("↺ forwards", font_size=20, color=P.FG),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to([4.3, 1.1, 0])
        kl = VGroup(
            layout.label(tro["name"], font_size=20, color=P.GREEN, weight="BOLD"),
            layout.label(f"a = {tro['a_au']:.2f} AU, tilt {tro['i_deg']:.0f}°", font_size=18,
                         color=P.GREEN),
            layout.label("↻ backwards", font_size=20, color=P.GREEN),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to([-5.2, -0.9, 0])
        self.play(FadeIn(sun), Create(jup_orbit), Create(tro_orbit), run_time=1.0)
        self.add(jup, kae)
        self.play(FadeIn(jl), FadeIn(kl), run_time=0.6)
        cap = layout.say(self, "This asteroid shares Jupiter's orbit but circles the Sun backwards",
                         hold=False)
        self.play(phase.animate.set_value(1.6 * np.pi), run_time=5.0, rate_func=linear)
        for m in (jup, kae):
            m.clear_updaters()

        # 2. clones run back 1 Myr with the giant planets: two integration steps
        band = d["band_deg"]
        coarse, fine = d["s1_paper_step"], d["s1_fine_step"]
        left, lpl = panel((-3.4, 0.5), f"step {coarse['step_days']:g} days, as the paper", band)
        right, rpl = panel((3.4, 0.5), f"step {fine['step_days']:g} days", band)
        c1, f1 = snapshot(coarse, 1.0e6), snapshot(fine, 1.0e6)
        ldots, lmoves = clone_cloud(lpl, tro, c1)
        rdots, rmoves = clone_cloud(rpl, tro, f1)
        scope = layout.label(
            f"{coarse['originals']} clones each, 1 million years back; the paper ran "
            f"{d['paper_clones']:,} for {d['paper_span_myr']:g} million; no Planet9",
            font_size=18, color=P.SUBTLE).move_to([0, 2.95, 0])
        self.play(FadeOut(VGroup(sun, jup_orbit, tro_orbit, jup, kae, jl, kl)),
                  FadeIn(left), FadeIn(right), FadeIn(scope), run_time=1.0)
        cap = layout.say(self, "Run copies of it back in time with the four giant planets and nothing else",
                         cap, hold=False)
        self.play(FadeIn(ldots), FadeIn(rdots), run_time=1.0)
        self.wait(1.5)
        cap = layout.say(self, "At the paper's step they tilt over towards polar orbits", cap,
                         hold=False)
        self.play(*lmoves, run_time=3.5)
        self.wait(1.0)
        cap = layout.say(self, f"At a step {coarse['step_days'] / fine['step_days']:.0f} times shorter, every copy stays beside Jupiter", cap,
                         hold=False)
        self.play(*rmoves, run_time=2.5)
        key = layout.label(f"orange band: tilt {band[0]:g}–{band[1]:g}°", font_size=17,
                           color=P.ORANGE).move_to([0, -1.95, 0])
        self.play(FadeIn(key), Indicate(rdots, scale_factor=1.3), run_time=1.2)
        self.wait(2.0)

        # 3. the shares at 1 Myr against the paper's Fig. 1b
        fig = d["fig1b"]
        rows = [("tilt 90–135°", c1["frac_i_90_135"], f1["frac_i_90_135"], fig["frac_i_90_135"]),
                ("tilt above 135°", c1["frac_i_above_135"], f1["frac_i_above_135"],
                 fig["frac_i_above_135"]),
                ("prograde, below 90°", c1["frac_prograde"], f1["frac_prograde"],
                 fig["frac_prograde"])]
        x0, width = -2.0, 6.0
        bars = VGroup()
        for j, (name, ours, fine_v, pub) in enumerate(rows):
            y = 1.9 - 1.15 * j
            lab = layout.label(name, font_size=18).next_to([x0, y, 0], LEFT, buff=0.25)
            bar = Rectangle(width=max(width * ours, 0.02), height=0.32, stroke_width=0)
            bar.set_fill(P.GREEN, opacity=0.75).move_to([x0, y + 0.12, 0], aligned_edge=LEFT)
            fbar = Rectangle(width=max(width * fine_v, 0.02), height=0.16, stroke_width=0)
            fbar.set_fill(P.PURPLE, opacity=0.8).move_to([x0, y - 0.18, 0], aligned_edge=LEFT)
            tick = Line([x0 + width * pub, y - 0.35, 0], [x0 + width * pub, y + 0.38, 0],
                        color=P.FG, stroke_width=4)
            nums = layout.label(f"{ours:.0%} at {coarse['step_days']:g} d, {fine_v:.0%} at "
                                f"{fine['step_days']:g} d; figure {pub:.0%}", font_size=17,
                                color=P.SUBTLE).next_to(fbar, DOWN, buff=0.1).align_to(bar, LEFT)
            bars.add(VGroup(lab, bar, fbar, tick, nums))
        key2 = layout.label("white tick: read off the paper's Fig. 1b (good to about 10 points)",
                            font_size=17, color=P.SUBTLE).move_to([0.5, 2.75, 0])
        self.play(FadeOut(VGroup(left, right, ldots, rdots, key, scope)), run_time=0.6)
        cap = layout.say(self, "At the paper's step our shares match its figure; at the finer step they do not",
                         cap, hold=False)
        self.play(*[GrowFromEdge(b[1], LEFT) for b in bars], *[GrowFromEdge(b[2], LEFT) for b in bars],
                  *[FadeIn(VGroup(b[0], b[3], b[4])) for b in bars], FadeIn(key2), run_time=1.8)
        self.wait(2.5)
        disp = d["dispersal_10ka"]
        spread = layout.label(
            f"spread after 10,000 years: {disp[0]['iqr_deg']:.1f}° at {disp[0]['step_days']:g} d, "
            f"{disp[1]['iqr_deg']:.2f}° at {disp[1]['step_days']:g} d; figure {d['fig1a_iqr_deg']:.0f}°",
            font_size=18, color=P.FG).move_to([0, -1.75, 0])
        cap = layout.say(self, "Even the first ten thousand years of spreading needs the long step", cap,
                         hold=False)
        self.play(FadeIn(spread, shift=UP * 0.1), run_time=0.8)
        self.wait(3.0)
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(
            self, f"At 1 Myr, {d['frac_i_90_135_1ma']:.0%} at 90–135° (figure: "
            f"{fig['frac_i_90_135']:.0%}) at the paper's step; {d['fine_frac_i_90_135_1ma']:.0%} at {fine['step_days']:g} days.",
            settle=1)
