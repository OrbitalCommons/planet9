"""Brown & Batygin (2021) -- a search for Planet Nine in the ZTF archive.

The first search scored against the whole predicted population: every synthetic
Planet Nine drawn from the orbit posterior is placed on the sky with its
brightness, and the ZTF survey model decides whether three years of public
images would have linked it. Nothing was found, so every member ZTF would have
caught is ruled out -- the bright, nearby ones. Reproduced in p9-2021-ztf;
the population, detection probabilities and efficiency curve shown here are the
crate's own (anim.json -> papers -> p9-2021-ztf).
"""
from types import SimpleNamespace

import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    FadeIn,
    FadeOut,
    LaggedStart,
    Scene,
    SurroundingRectangle,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim.plot import Plot
from p9_manim import dataio, layout, paper, sky, widgets

CRATE = "p9-2021-ztf"


class Ztf2021(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        pop = d["population"]
        frac = d["ztf"]
        dec_limit = d["dec_limit_deg"]
        published = d["published_ztf"]

        self.add(paper.scene_header(CRATE))

        # 1. where the predicted planet could be tonight
        m = sky.SkyMap(width=9.6, dec_range=(-75, 75), centre=(-1.4, 0.55, 0.0))
        ecl, gal = m.reference_curves()
        caught = [s for s in pop if s["p_detect"] >= 0.5]
        missed = [s for s in pop if s["p_detect"] < 0.5]
        dots_c = m.dots(caught, color=P.TEAL)
        dots_m = m.dots(missed, color=P.TEAL)
        self.play(FadeIn(m), Create(ecl), Create(gal), run_time=1.0)
        self.play(FadeIn(dots_c, lag_ratio=0.02), FadeIn(dots_m, lag_ratio=0.02), run_time=1.4)
        cap = layout.say(self, f"We draw {len(pop)} Planet Nines from the predicted orbits.")

        # 2. what ZTF can see
        foot = m.dec_band(dec_limit, 90)
        foot_lab = layout.label(f"ZTF sees north of {dec_limit:.0f}°", font_size=17,
                                color=P.PURPLE)
        foot_lab.next_to(m.p(8, dec_limit), DOWN, buff=0.3).align_to(m.p(8, 0), RIGHT)
        self.play(FadeIn(foot), FadeIn(foot_lab), run_time=0.9)
        cap = layout.say(self, "ZTF images the northern sky every few nights.", cap)

        # 3. the ones it would have linked are ruled out, counted as they go
        share = ValueTracker(0.0)

        def tally():
            rows = VGroup(
                layout.label("predicted orbits\nruled out", font_size=17, color=P.FG,
                             line_spacing=0.9),
                layout.label(f"{100 * share.get_value():.1f}%", font_size=30, color=P.RED,
                             weight="BOLD"),
                layout.label(f"paper: {100 * published:.1f}%", font_size=16, color=P.SUBTLE),
            ).arrange(DOWN, buff=0.12)
            box = SurroundingRectangle(rows, color=P.RED, buff=0.2, corner_radius=0.08)
            box.set_fill(P.RED, opacity=0.06)
            g = VGroup(box, rows)
            return g.next_to(m.frame, RIGHT, buff=0.35).align_to(m.frame, UP)

        board = always_redraw(tally)
        self.play(FadeIn(board), run_time=0.4)
        cap = layout.say(self, "It found nothing, so the planets it would catch are ruled out.",
                         cap, hold=False)
        self.play(LaggedStart(*[x.animate.set_color(P.RED) for x in dots_c], lag_ratio=0.004),
                  dots_m.animate.set_opacity(0.55), share.animate.set_value(frac),
                  run_time=3.0)
        self.wait(1.5)
        self.play(FadeOut(VGroup(m, ecl, gal, foot, foot_lab, dots_c, dots_m, board, cap)),
                  run_time=0.4)

        # 4. why the survivors survive: they are faint
        v = np.array([s["v_mag"] for s in pop])
        pdet = np.array([s["p_detect"] for s in pop])
        edges = np.arange(17.0, 26.01, 0.5)
        hit, _ = np.histogram(v, bins=edges, weights=pdet)
        tot, _ = np.histogram(v, bins=edges)
        top = max(20, int(np.ceil(tot.max() / 20.0) * 20))
        eff = d["efficiency"]
        half = float(np.interp(-0.5, -np.array(eff["fraction"]), eff["v_mag"]))
        plot = Plot([17, 26], [0, top], list(range(17, 27)), list(range(0, top + 1, top // 4)),
                    "apparent magnitude V (fainter to the right)", "predicted planets",
                    centre=(0.35, 0.45), height=4.2)
        axes = SimpleNamespace(c2p=plot.p)
        bars_all = widgets.histogram(axes, edges, tot, color=P.TEAL, opacity=0.55)
        bars_hit = widgets.histogram(axes, edges, hit, color=P.RED, opacity=0.85)
        self.play(FadeIn(plot), FadeIn(bars_all, lag_ratio=0.05), run_time=1.2)
        cap = layout.say(self, "We sort the same planets by how bright they look.")

        depth = plot.vline(half, P.PURPLE, y_from=0, y_to=top)
        depth_lab = layout.label(f"ZTF links half of them at V = {half:.1f}", font_size=17,
                                 color=P.PURPLE)
        depth_lab.next_to(depth.get_end(), UP, buff=0.1)
        legend = VGroup(
            layout.label("ruled out by ZTF", font_size=18, color=P.RED),
            layout.label("still hidden: too faint,\nor too far south", font_size=18,
                         color=P.TEAL, line_spacing=0.9),
        ).arrange(DOWN, buff=0.18, aligned_edge=LEFT)
        legend.next_to(plot.p(26, 0.92 * top), DOWN + LEFT, buff=0.0)
        self.play(Create(depth), FadeIn(depth_lab), run_time=0.7)
        self.play(FadeIn(bars_hit, lag_ratio=0.15), FadeIn(legend[0]), run_time=1.8)
        self.play(FadeIn(legend[1]), run_time=0.4)
        cap = layout.say(self, "The bright ones are ruled out; the faint ones survive.", cap)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"ZTF rules out {100 * frac:.0f}% of the predicted orbits: "
            "the bright, nearby ones.", settle=1.0)
