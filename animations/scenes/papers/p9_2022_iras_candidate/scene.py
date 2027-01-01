"""Rowan-Robinson (2021) -- a search for Planet 9 in the IRAS data.

IRAS scanned each patch of sky on passes weeks to months apart. A body a few
hundred AU away shifts by arcminutes between passes because the Earth itself
moves, so Planet Nine would appear as a 60 µm source seen on some passes and
a lone detection nearby on another. Of several hundred such pairings one
survives: a 0.57 Jy source that moved 20 arcmin in 12 weeks. Reproduced in
p9-2022-iras-candidate: the chance-pairing estimate, the flux-distance curves,
the refit of the Sect. 6.5 parallax-plus-drift orbit to the Table 1 positions
and the predicted population are the crate's own
(anim.json -> papers -> p9-2022-iras-candidate).
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Arrow,
    Create,
    Dot,
    Ellipse,
    FadeIn,
    FadeOut,
    LaggedStart,
    Scene,
    Star,
    SurroundingRectangle,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper, sky

CRATE = "p9-2022-iras-candidate"

# Stage layout for the parallax loop (not data): its half-width on screen, and
# where on the loop the first sighting is drawn. The phase is unknown; only the
# hop between the sightings is measured.
LOOP_HALF_WIDTH = 2.0
FIRST_SIGHTING = np.radians(135.0)
GRID_COLUMNS = 38


def _readout(title, value, note, colour):
    """A boxed number with a readable title and comparison."""
    rows = [layout.label(title, font_size=17, color=P.FG, line_spacing=0.9),
            layout.label(value, font_size=28, color=colour, weight="BOLD"),
            layout.label(note, font_size=16, color=P.SUBTLE, line_spacing=0.9)]
    g = VGroup(*rows).arrange(DOWN, buff=0.12)
    box = SurroundingRectangle(g, color=colour, buff=0.18, corner_radius=0.08)
    box.set_fill(colour, opacity=0.06)
    return VGroup(box, g)


class IrasCandidate2022(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        c = d["candidate"]
        self.add(paper.scene_header(CRATE))

        # 1. why a distant planet shows up as a pair of mismatched sources
        a = d["parallax_semi_major_arcmin"]
        b = a * np.sin(np.radians(c["ecliptic_lat_deg"]))
        per_arcmin = LOOP_HALF_WIDTH / a
        centre = np.array([0.0, 0.6, 0])

        def on_loop(th):
            return centre + per_arcmin * np.array([a * np.cos(th), b * np.sin(th), 0])

        ell = Ellipse(width=2 * a * per_arcmin, height=2 * b * per_arcmin, color=P.SUBTLE,
                      stroke_width=1.8).move_to(centre)
        ell_lab = layout.label(
            f"one year of parallax at {d['published_distance_au']:.0f} AU: "
            f"{2 * a:.0f} arcmin across", font_size=17, color=P.FG)
        ell_lab.next_to(ell, DOWN, buff=0.25)
        th = ValueTracker(FIRST_SIGHTING - 2 * np.pi)
        body = always_redraw(lambda: Dot(on_loop(th.get_value()), radius=0.1, color=P.GREEN))
        self.play(Create(ell), FadeIn(ell_lab), FadeIn(body), run_time=1.0)
        cap = layout.say(self, "As the Earth circles the Sun, a distant body traces a small loop",
                         hold=False)
        self.play(th.animate.set_value(FIRST_SIGHTING), run_time=3.2, rate_func=lambda x: x)

        # the chord between the sightings equals the measured motion
        sweep = 2 * np.arcsin(min(1.0, c["motion_arcmin"] / (2 * a)))
        p1, p3 = on_loop(FIRST_SIGHTING), on_loop(FIRST_SIGHTING + sweep)
        d1 = Dot(p1, radius=0.1, color=P.GREEN)
        l1 = layout.label("passes 1 and 2", font_size=18, color=P.GREEN)
        l1.next_to(d1, LEFT, buff=0.18)
        self.play(FadeIn(d1, scale=2.5), FadeIn(l1), run_time=0.5)
        cap = layout.say(self, "IRAS saw it twice in one place, then once nearby", cap,
                         hold=False)
        self.play(th.animate.set_value(FIRST_SIGHTING + sweep), run_time=1.8)
        l3 = layout.label("pass 4", font_size=18, color=P.GREEN)
        l3.next_to(p3, LEFT, buff=0.28)
        hop = Arrow(p1, p3, buff=0.14, color=P.ORANGE, stroke_width=3)
        hop_lab = layout.label(
            f"{c['motion_arcmin']:.0f} arcmin in {c['motion_weeks']:.0f} weeks", font_size=18,
            color=P.ORANGE)
        hop_lab.next_to(hop.get_center(), RIGHT, buff=0.25)
        self.play(FadeIn(l3), Create(hop), FadeIn(hop_lab), run_time=0.8)
        self.wait(1.6)
        self.play(FadeOut(VGroup(ell, ell_lab, body, d1, l1, l3, hop, hop_lab, cap)),
                  run_time=0.4)

        # 2. hundreds of such pairings, one survivor
        n = int(d["published_associations"])
        dots = VGroup(*[Dot(radius=0.045, color=P.GREEN) for _ in range(n)])
        dots.arrange_in_grid(cols=GRID_COLUMNS, buff=0.11).move_to(UP * 0.35)
        count = layout.label(f"{n} such pairings in the IRAS catalogues", font_size=18,
                             color=P.GREEN)
        chance = layout.label(
            f"expected from unrelated sources alone: about {d['chance_associations']:,.0f}",
            font_size=18, color=P.ORANGE)
        heads = VGroup(count, chance).arrange(DOWN, buff=0.14).next_to(dots, UP, buff=0.3)
        self.play(FadeIn(dots, lag_ratio=0.002), FadeIn(count), run_time=1.6)
        self.play(FadeIn(chance), run_time=0.5)
        cap = layout.say(self, "Chance pairings of unrelated sources can explain every one")

        keep = dots[n // 2 + GRID_COLUMNS // 2]
        others = [x for x in dots if x is not keep]
        cap = layout.say(self, "Checking every pass in the raw scans leaves a single candidate",
                         cap, hold=False)
        self.play(LaggedStart(*[x.animate.set_color(P.RED).set_opacity(0.3) for x in others],
                              lag_ratio=0.002), keep.animate.scale(2.4), run_time=2.6)
        self.wait(1.2)
        self.play(FadeOut(VGroup(dots, heads, cap)), run_time=0.4)

        # 3. how far away a 0.57 Jy source would be
        dist = np.array(d["distance_au"])
        cvs = d["curves"]
        mid = np.array(cvs[len(cvs) // 2]["flux_60um_jy"])
        top = np.array(cvs[-1]["flux_60um_jy"])
        plot = Plot([100, 450], [0.05, 3.0], [100, 150, 200, 250, 300, 350, 400, 450],
                    [0.1, 0.3, 1, 3], "distance from the Sun (AU)", "60 µm flux density (Jy)",
                    y_log=True, centre=(-1.2, 0.5), width=8.4, height=4.3)
        curves = VGroup(*[plot.curve(dist, cv["flux_60um_jy"], P.BLUE,
                                     stroke_width=3.0 if cv is cvs[len(cvs) // 2] else 1.8)
                          for cv in cvs])
        cl = layout.label(f"{d['published_mass_lo']:.0f}-{d['published_mass_hi']:.0f} Earth "
                          f"masses at {d['model_temp_k']:.0f} K", font_size=17, color=P.BLUE)
        cl.next_to(plot.p(310, float(np.interp(310, dist, top))), UP + RIGHT, buff=0.12)
        flux = plot.hline(c["flux_60um_jy"], P.GREEN)
        flux_lab = layout.label(f"candidate: {c['flux_60um_jy']:.2f} Jy", font_size=17,
                                color=P.GREEN)
        flux_lab.next_to(plot.p(450, c["flux_60um_jy"]), UP + LEFT, buff=0.08)
        self.play(FadeIn(plot), Create(curves), FadeIn(cl), run_time=1.4)
        self.play(Create(flux), FadeIn(flux_lab), run_time=0.6)
        cap = layout.say(self, "A planet's heat fades as distance squared", hold=False)

        # slide the model planet outward until it is as faint as the candidate
        x = ValueTracker(float(dist[0]))
        planet = always_redraw(lambda: Dot(
            plot.p(x.get_value(), float(np.interp(x.get_value(), dist, mid))), radius=0.09,
            color=P.GREEN))
        self.play(FadeIn(planet), run_time=0.3)
        self.play(x.animate.set_value(d["implied_distance_au"]), run_time=2.4)
        lo = min(cv["implied_distance_au"] for cv in cvs)
        hi = max(cv["implied_distance_au"] for cv in cvs)
        hits = VGroup(*[Dot(plot.p(cv["implied_distance_au"], c["flux_60um_jy"]), radius=0.07,
                            color=P.GREEN) for cv in cvs])
        temps = [cv["temperature_at_published_distance_k"] for cv in cvs]
        pub_au, pub_err = d["published_distance_au"], d["published_distance_err_au"]
        pub = plot.band(pub_au - pub_err, pub_au + pub_err, 0.05, 3.0, P.FG, opacity=0.1)
        pub_lab = layout.label(
            f"paper’s orbit fit: {pub_au:.0f} ± {pub_err:.0f} AU\nneeds {min(temps):.0f}-{max(temps):.0f} K",
            font_size=17, color=P.FG, line_spacing=0.9)
        pub_lab.next_to(plot.p(pub_au + pub_err, 3.0), DOWN + RIGHT, buff=0.12)
        fit = d["orbit_fit"]["fit"]
        box = _readout("thermal-model distance", f"{lo:.0f}-{hi:.0f} AU",
                       f"paper's orbit fit: {pub_au:.0f} ± {pub_err:.0f} AU\n"
                       f"our refit of its positions: {fit['distance_au']:.0f} AU\n"
                       f"({fit['distance_lo_au']:.0f}-{fit['distance_hi_au']:.0f} AU)",
                       P.GREEN)
        box.to_edge(RIGHT, buff=0.5).align_to(plot.p(0, 2.2), UP)
        self.play(FadeIn(hits), FadeIn(box), run_time=0.6)
        self.play(FadeIn(pub), FadeIn(pub_lab), run_time=0.6)
        cap = layout.say(
            self, f"At {d['model_temp_k']:.0f} K it sits {lo:.0f}-{hi:.0f} AU away, "
            "from heat alone. Fitting its motion again gives "
            f"{fit['distance_au']:.0f} AU.", cap)
        self.play(FadeOut(VGroup(plot, curves, cl, flux, flux_lab, planet, hits, pub, pub_lab,
                                 box, cap)), run_time=0.4)

        # 4. where it is, against where Planet Nine is predicted to be
        m = sky.SkyMap(width=9.4, dec_range=(-80, 80), centre=(-1.5, 0.35, 0.0))
        ecl, gal = m.reference_curves()
        pop = m.dots(d["population"], color=P.TEAL, radius=0.028)
        reach = _readout("predicted orbits stay",
                         f"within {d['population_max_ecliptic_lat_deg']:.0f}°",
                         "of the ecliptic", P.TEAL)
        reach.next_to(m.frame, RIGHT, buff=0.35).align_to(m.frame, UP)
        self.play(FadeIn(m), Create(ecl), Create(gal), FadeIn(pop, lag_ratio=0.02), run_time=1.6)
        self.play(FadeIn(reach), run_time=0.5)
        cap = layout.say(self, "Predicted Planet9s hug the ecliptic")

        star = Star(n=5, outer_radius=0.17, color=P.GREEN).set_fill(P.GREEN, 1.0)
        star.move_to(m.p(c["ra_deg"], c["dec_deg"]))
        star_lab = layout.label("the IRAS candidate", font_size=17, color=P.GREEN)
        star_lab.next_to(m.p(c["ra_deg"], 80), UP, buff=0.1)
        off = _readout("the candidate sits", f"{c['ecliptic_lat_deg']:.0f}°",
                       "from the ecliptic", P.GREEN)
        off.next_to(reach, DOWN, buff=0.3)
        self.play(FadeIn(star, scale=3.0), FadeIn(star_lab), run_time=0.8)
        self.play(FadeIn(off), run_time=0.5)
        cap = layout.say(self, "The candidate is far off every predicted orbit, and unconfirmed",
                         cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"One IRAS mover survives, {c['ecliptic_lat_deg']:.0f}° off the ecliptic: "
            "not Planet9's sky.", settle=1.0)
