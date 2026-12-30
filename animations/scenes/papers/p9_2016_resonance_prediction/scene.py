"""Malhotra, Volk & Wang (2016) -- corralling a distant planet with resonances.

The four objects selected by the paper have periods close to simple
ratios of one another. If each sits in an N:1 or N:2 mean-motion resonance with
an unseen outer planet, the planet's period follows from theirs. The scene
slides a candidate planet outward, carrying its ladder of resonant distances
across the four real orbits, then shows the crate's scan of the misfit against
the planet's semi-major axis. Reproduced in p9-2016-resonance-prediction; every
number is the crate's own (anim.json -> papers -> p9-2016-resonance-prediction).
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
    Indicate,
    Line,
    NumberLine,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
    rate_functions,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, widgets

CRATE = "p9-2016-resonance-prediction"

A_LO, A_HI = 140.0, 720.0
LINE_Y = -0.4


class ResonancePrediction2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        best = d["best_a9_au"]
        matches = d["matches_best"]
        n_word = layout.count_word(len(matches))
        ladder = d["ladder"]

        self.add(paper.scene_header(CRATE))

        # 1. the four selected objects on a distance line
        nl = NumberLine(x_range=[A_LO, A_HI, 100], length=12.4, color=P.MUTED,
                        include_tip=False, stroke_width=2)
        nl.move_to([0, LINE_Y, 0])
        nums = VGroup(*[
            layout.label(f"{a}", font_size=16, color=P.FG).next_to(nl.n2p(a), DOWN, buff=1.3)
            for a in range(200, 701, 100)])
        axis_name = layout.label("semi-major axis (AU)", font_size=18, color=P.FG)
        axis_name.next_to(nums, DOWN, buff=0.15)
        self.play(Create(nl), FadeIn(nums), FadeIn(axis_name))

        etnos = VGroup()
        order = sorted(matches, key=lambda m: m["a_au"])
        for k, m in enumerate(order):
            p = nl.n2p(m["a_au"])
            dot = Dot(p, radius=0.09, color=P.GREEN).set_z_index(4)
            top = p + UP * (1.2 + 0.95 * (k % 2))
            lead = Line(p, top, color=P.GREEN, stroke_width=1.2).set_stroke(opacity=0.6)
            name = layout.label(m["name"], font_size=19, color=P.GREEN, weight="BOLD")
            per = layout.label(f"{m['period_yr']:,.0f} yr", font_size=16, color=P.FG)
            tag = VGroup(name, per).arrange(DOWN, buff=0.06).next_to(top, UP, buff=0.06)
            etnos.add(VGroup(dot, lead, tag))
        self.play(FadeIn(etnos, lag_ratio=0.2), run_time=1.6)
        cap = layout.say(self, f"The {n_word} orbits used by this paper.", settle=0.4)

        # 2. a candidate planet and the resonant distances it implies
        a_start = A_HI - 20.0
        a9 = ValueTracker(a_start)

        def x_of(a):
            return nl.n2p(a)[0]

        planet = Dot(radius=0.13, color=P.BLUE).set_z_index(5)
        planet_lab = layout.label("candidate planet", font_size=17, color=P.BLUE, weight="BOLD")

        def place_planet(_):
            planet.move_to([x_of(a9.get_value()), LINE_Y, 0])
            planet_lab.next_to(planet, UP, buff=0.22)

        planet.add_updater(place_planet)
        place_planet(None)

        rungs = VGroup()
        ladder = sorted(ladder, key=lambda r: r["a_res_au"])
        for k, r in enumerate(ladder):
            frac = (r["q"] / r["p"]) ** (2.0 / 3.0)
            tick = Line([0, LINE_Y - 0.28, 0], [0, LINE_Y + 0.28, 0], color=P.ORANGE,
                        stroke_width=2.5)
            lab = layout.label(f"{r['p']}:{r['q']}", font_size=16, color=P.ORANGE)
            lab.next_to(tick, DOWN, buff=0.06 + 0.27 * (k % 3))
            rung = VGroup(tick, lab)

            def place(mob, frac=frac):
                a = frac * a9.get_value()
                mob.set_x(x_of(a))
                mob.set_opacity(1.0 if a >= A_LO + 5 else 0.0)

            rung.add_updater(place)
            place(rung)
            rungs.add(rung)

        self.play(FadeIn(planet), FadeIn(planet_lab), FadeIn(rungs), run_time=0.8)
        cap = layout.say(self, "A planet holds objects at fixed period ratios: N:1 and N:2.",
                         cap, hold=False)
        self.play(a9.animate.set_value(a_start - 120.0), run_time=4.0,
                  rate_func=rate_functions.smooth)

        cap = layout.say(self, f"With the planet at {best:.0f} AU, the ladder lands on "
                               f"all {n_word}.",
                         cap, hold=False)
        self.play(a9.animate.set_value(best), run_time=2.6)
        planet.clear_updaters()
        hit = {(m["p"], m["q"]) for m in matches}
        dim = []
        for rung, r in zip(rungs, ladder):
            rung.clear_updaters()
            if (r["p"], r["q"]) not in hit:
                dim.append(rung.animate.set_opacity(0.25))
        self.play(*dim, run_time=0.8)
        self.wait(1.0)
        sedna = next(m for m in matches if m["name"] == "Sedna")
        cap = layout.say(
            self, f"Sedna, for one, circles {sedna['p']} times for every {sedna['q']} "
            "of the planet's.", cap, hold=False)
        sedna_rung = next(rung for rung, r in zip(rungs, ladder)
                          if (r["p"], r["q"]) == (sedna["p"], sedna["q"]))
        self.play(Indicate(sedna_rung, color=P.ORANGE, scale_factor=1.5), run_time=1.6)
        self.wait(1.4)
        line_group = VGroup(nl, nums, axis_name, etnos, planet, planet_lab, rungs)

        # 3. the scan: how sharply do the four orbits pick the planet?
        s = d["scan"]
        xs, ys = np.array(s["a9_au"]), np.array(s["residual"])
        ax, labels = widgets.labeled_axes(
            [500, 900, 100], [0, 0.3, 0.1],
            x_label="candidate planet semi-major axis (AU)",
            numbers=True, x_length=10.0, y_length=4.3, shift_down=-0.35, font_size=22)
        labels.add(layout.label("average miss from an N:1 or N:2 ratio", font_size=17,
                                color=P.FG).rotate(np.pi / 2).next_to(ax, LEFT, buff=0.15))
        curve = widgets.curve(ax, xs, ys, color=P.ORANGE, stroke_width=2.5)
        self.play(FadeOut(line_group), run_time=0.6)
        self.play(Create(ax), FadeIn(labels), run_time=0.8)
        cap = layout.say(self, f"Try every distance: how far do the {n_word} periods miss?", cap,
                         hold=False)
        self.play(Create(curve), run_time=2.6)

        probe_a = ValueTracker(float(xs[-1]))
        probe = always_redraw(lambda: Dot(
            ax.c2p(probe_a.get_value(), float(np.interp(probe_a.get_value(), xs, ys))),
            radius=0.09, color=P.BLUE).set_z_index(5))
        self.play(FadeIn(probe), run_time=0.3)
        self.play(probe_a.animate.set_value(best), run_time=2.2, rate_func=rate_functions.smooth)
        probe.clear_updaters()
        here = widgets.marker_line(ax, best, (0, 0.27), f"smallest miss  {best:.0f} AU",
                                   color=P.BLUE, font_size=16, side=LEFT)
        pub = widgets.marker_line(ax, d["published_a9_au"], (0, 0.22),
                                  f"paper  {d['published_a9_au']:.0f} AU", color=P.FG,
                                  font_size=16, side=RIGHT)
        tally = paper.result_readout(
            "implied orbital period", f"{d['best_period_yr']:,.0f} yr", color=P.BLUE).scale(0.8)
        tally[1][0].set_color(P.FG)
        tally.move_to(ax.c2p(820, 0.05))
        pub_period = layout.label(f"paper: {d['published_period_yr']:,.0f} yr", font_size=16,
                                  color=P.FG)
        pub_period.next_to(tally, UP, buff=0.1)
        self.play(Create(here), Create(pub), run_time=0.8)
        cap = layout.say(
            self, f"Only {100 * d['fraction_as_good_as_published']:.0f}% of trial distances fit "
            f"as well as the paper's {d['published_a9_au']:.0f} AU.", cap, hold=False)
        self.play(FadeIn(tally), FadeIn(pub_period), run_time=0.8)
        self.wait(2.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"{layout.count_word(len(matches), capital=True)} orbital periods point to "
                  f"one planet near {best:.0f} AU.", settle=1.0)
