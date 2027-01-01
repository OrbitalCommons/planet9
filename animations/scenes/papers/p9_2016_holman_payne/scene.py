"""Holman & Payne (2016) -- Cassini range observations as a finder chart.

The paper fits Cassini range residuals, read off the plots of Fienga et al.
(2016), with a tidal perturber that is free in direction and strength, and turns
the ranging into a preferred patch of sky and a preferred tide (mass over
distance cubed). That fit is not redone here: it would need those plots
digitised by eye. The reproduction crate lays
the Batygin & Brown orbit on the sky and asks, point by point, whether a planet
there would push the Earth-Saturn range past the ranging precision.

Everything drawn comes from anim.json -> papers -> p9-2016-holman-payne: the
orbit's sky track with its range signal, the reproduced favoured position, the
heaviest planet that stays under the precision at each distance, and the
paper's region and tidal range as labelled comparisons.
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
    Line,
    Polygon,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, sky, timing
from p9_manim.plot import Plot

CRATE = "p9-2016-holman-payne"


def runs_by_flag(track):
    """Split the closed sky track into runs of constant verdict; neighbouring
    runs share their boundary point so the drawn curve has no gaps."""
    n = len(track)
    start = next(k for k in range(n) if track[k]["excluded"] != track[k - 1]["excluded"])
    out, cur = [], [track[start]]
    for j in range(1, n + 1):
        pt = track[(start + j) % n]
        if pt["excluded"] != cur[-1]["excluded"]:
            out.append((cur[-1]["excluded"], cur + [pt]))
            cur = [pt]
        else:
            cur.append(pt)
    return out


class HolmanPayne2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        orbit, pub, fav = d["orbit"], d["published"], d["favored"]
        track = d["track"]

        self.add(paper.scene_header(CRATE))

        # 1. the reference orbit on the sky, judged by the ranging
        m = sky.SkyMap(width=9.0, dec_range=(-75, 75), centre=(-1.5, 0.5, 0.0))
        ecl, gal = m.reference_curves()
        self.play(FadeIn(m), run_time=0.7)
        self.play(Create(ecl), Create(gal), run_time=0.9)

        lines = VGroup()
        for excluded, pts in runs_by_flag(track):
            lines.add(m.polyline([(p["ra_deg"], p["dec_deg"]) for p in pts],
                                 color=P.RED if excluded else P.TEAL, stroke_width=4.0))

        def swatch(color, text):
            mark = Line(LEFT * 0.2, RIGHT * 0.2, color=color, stroke_width=4)
            return VGroup(mark, layout.label(text, font_size=16, color=color)
                          ).arrange(RIGHT, buff=0.15)

        key = VGroup(
            swatch(P.RED, f"signal above {d['precision_m']:.0f} m"),
            swatch(P.TEAL, "signal below it"),
            swatch(P.ORANGE, "ecliptic"),
            swatch(P.PURPLE, "galactic plane"),
        ).arrange(DOWN, buff=0.2, aligned_edge=LEFT)
        key.move_to([5.0, 1.55, 0])
        self.play(Create(lines), FadeIn(key), run_time=1.8)
        cap = layout.say(
            self, f"A {orbit['mass_earth']:.0f} M⊕ planet at each point of its orbit, judged "
                  "by Cassini's range.")

        # walk a planet along the track and read what Cassini would see
        k = ValueTracker(0.0)

        def here():
            return track[int(round(k.get_value())) % len(track)]

        walker = always_redraw(lambda: Dot(m.p(here()["ra_deg"], here()["dec_deg"]), radius=0.1,
                                           color=P.BLUE).set_z_index(6))

        def meter():
            p = here()
            col = P.RED if p["excluded"] else P.TEAL
            g = VGroup(
                layout.label("a planet here:", font_size=16),
                layout.label(f"{p['r_au']:.0f} AU from the Sun", font_size=17),
                layout.label(f"range signal {p['residual_m']:.0f} m", font_size=20, color=col,
                             weight="BOLD"),
                layout.label("Cassini would see it" if p["excluded"] else "hidden in the noise",
                             font_size=16, color=col),
            ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
            return g.move_to([5.0, -0.75, 0])

        readout = always_redraw(meter)
        self.play(FadeIn(walker), FadeIn(readout), run_time=0.5)
        cap = layout.say(self, "Near perihelion the tug is loud. Far out it sinks into the noise.",
                         cap, hold=False)
        self.play(k.animate.set_value(len(track) - 1), run_time=6.0, rate_func=lambda t: t)
        map_all = VGroup(m, ecl, gal, lines, key)

        # 2. how heavy, how far
        out = [p for p in track if p["nu_deg"] <= 180.0]
        r = np.array([p["r_au"] for p in out])
        ceiling = np.array([p["max_mass_earth"] for p in out])
        x0, x1, y0, y1 = 250.0, 1150.0, 0.3, 100.0
        ax = Plot((x0, x1), (y0, y1), list(range(300, 1101, 200)), [0.3, 1, 3, 10, 30, 100],
                  "distance from the Sun along the orbit  (AU)", "planet mass  (M⊕)",
                  width=10.0, height=4.1, centre=(0.3, 0.6), y_log=True)

        rr = np.linspace(x0, x1, 60)
        unit_m, unit_r = pub["tidal_unit_mass_earth"], pub["tidal_unit_distance_au"]
        t_lo, t_hi = pub["tidal_range"]
        edge_lo = np.clip(unit_m * t_lo * (rr / unit_r) ** 3, y0, y1)
        edge_hi = np.clip(unit_m * t_hi * (rr / unit_r) ** 3, y0, y1)
        wedge = Polygon(*[ax.p(x, y) for x, y in zip(rr, edge_lo)],
                        *[ax.p(x, y) for x, y in zip(rr[::-1], edge_hi[::-1])],
                        stroke_width=0).set_fill(P.GREEN, opacity=0.3)
        wedge_lab = layout.label(
            f"paper: favoured tide, {t_lo:g} to {t_hi:g} times\n"
            f"that of {unit_m:.0f} M⊕ at {unit_r:.0f} AU",
            font_size=16, color=P.GREEN, line_spacing=0.9)
        wedge_lab.move_to(ax.p(900, 0.75))

        curve = ax.curve(r, ceiling, P.RED, stroke_width=3.5)
        curve_lab = layout.label(
            f"reproduced: heaviest planet\nthat stays under {d['precision_m']:.0f} m",
            font_size=16, color=P.RED, line_spacing=0.9)
        curve_lab.move_to(ax.p(900, 3.0))
        nominal = Line(ax.p(x0, orbit["mass_earth"]), ax.p(x1, orbit["mass_earth"]),
                       color=P.BLUE, stroke_width=1.5).set_stroke(opacity=0.7)
        nominal_lab = layout.label(f"{orbit['mass_earth']:.0f} M⊕ Planet9", font_size=16,
                                   color=P.BLUE)
        nominal_lab.next_to(ax.p(x1, orbit["mass_earth"]), DOWN, buff=0.1, aligned_edge=RIGHT)

        self.play(FadeOut(VGroup(map_all, walker, readout)), FadeIn(ax), run_time=0.8)
        self.play(Create(nominal), FadeIn(nominal_lab), Create(curve), FadeIn(curve_lab),
                  run_time=1.4)
        cap = layout.say(self, "A tide is mass over distance cubed: a closer planet must be "
                               "lighter.", cap)
        self.play(FadeIn(wedge), FadeIn(wedge_lab), run_time=0.8)
        cap = layout.say(self, "The paper's fit favours a tide above that ceiling: a hint, "
                               "not a limit.", cap)

        # 3. the paper's preferred region and the reproduced favoured spot
        h = pub["half_extent_deg"]
        box = m.box(pub["ra_deg"] - h, pub["ra_deg"] + h, pub["dec_deg"] - h,
                    pub["dec_deg"] + h, color=P.GREEN, opacity=0.22, stroke_width=2.0)
        spot = Dot(m.p(fav["ra_deg"], fav["dec_deg"]), radius=0.09, color=P.ORANGE).set_z_index(4)
        found = VGroup(
            VGroup(Polygon([-0.2, -0.12, 0], [0.2, -0.12, 0], [0.2, 0.12, 0], [-0.2, 0.12, 0],
                           color=P.GREEN, stroke_width=2).set_fill(P.GREEN, opacity=0.22),
                   layout.label(
                       f"paper: RA {pub['ra_deg']:.0f}°,\nDec {pub['dec_deg']:.0f}°, ±{h:.0f}°",
                       font_size=16, color=P.GREEN, line_spacing=0.9)).arrange(RIGHT, buff=0.15),
            VGroup(Dot(radius=0.09, color=P.ORANGE).shift(RIGHT * 0.11),
                   layout.label(
                       f"ours, outbound half only:\nRA {fav['ra_deg']:.0f}°, "
                       f"Dec {fav['dec_deg']:.0f}°",
                       font_size=16, color=P.ORANGE, line_spacing=0.9)).arrange(RIGHT, buff=0.26),
        ).arrange(DOWN, buff=0.25, aligned_edge=LEFT)
        found.next_to(key, DOWN, buff=0.5, aligned_edge=LEFT)
        self.play(FadeOut(VGroup(ax, wedge, wedge_lab, curve, curve_lab, nominal, nominal_lab)),
                  FadeIn(map_all), run_time=0.8)
        self.play(FadeIn(box, scale=1.4), FadeIn(found[0]), run_time=0.8)
        self.play(FadeIn(spot, scale=2.0), FadeIn(found[1]), run_time=0.6)
        cap = layout.say(
            self, f"Searched only on the outbound half that holds the paper's patch, our "
                  f"quietest spot lands {d['offset_deg']:.0f}° from its centre: not a test.", cap)
        self.play(FadeOut(cap), run_time=0.3)

        # the planet walks out from perihelion to the favoured spot under the takeaway
        text = f"Cassini ranging becomes a finder chart: a {2 * h:.0f}°-wide patch of sky to search."
        stop = min(range(len(track)), key=lambda j: abs(track[j]["nu_deg"] - fav["nu_deg"]))
        k.set_value(0.0)
        tail = layout.takeaway(text)
        self.play(FadeIn(tail, shift=UP * 0.15), FadeIn(walker), run_time=0.8)
        self.play(k.animate.set_value(stop), run_time=timing.reading_time(text))
        self.wait(1.5)
