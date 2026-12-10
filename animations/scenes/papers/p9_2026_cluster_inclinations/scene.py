"""Bansal et al. (2026) -- distant TNO inclinations constrain the birth cluster.

A violent stellar encounter in the Sun's birth cluster would have left the
distant orbits steeply tilted; Planet Nine might have cooled them since. The
paper measures how cold the observed high-perihelion objects really are,
correcting for where each was found, and integrates both kinds of primordial
population beside Planet Nine. Reproduced in p9-2026-cluster-inclinations:
the sample in its mean plane, the debiasing (Brown 2001) probabilities, the
Kuiper-statistic scan and the width histories of a short, small integration
of each population are the crate's own (anim.json -> papers ->
p9-2026-cluster-inclinations); the paper's widths and the length of its
integration (published.integration_gyr) are labelled as the paper's.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    Indicate,
    Polygon,
    Scene,
    Transform,
    ValueTracker,
    VGroup,
    always_redraw,
    linear,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, plot

CRATE = "p9-2026-cluster-inclinations"


def pp_dots(pl, probs, color):
    n = len(probs)
    return VGroup(*[Dot(pl.p((k + 1) / (n + 1), p), radius=0.07, color=color)
                    for k, p in enumerate(probs)])


def lines(texts, font_size, color, buff=0.1, weight="NORMAL"):
    return VGroup(*[layout.label(s, font_size=font_size, color=color, weight=weight)
                    for s in texts]).arrange(DOWN, buff=buff, aligned_edge=LEFT)


class ClusterInclinations2026(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        objs = d["objects"]
        pub = d["published"]
        w_best, w_lo, w_hi = d["w_best_deg"], d["w_lo_deg"], d["w_hi_deg"]
        w_hot = pub["w_cluster_influenced_deg"][0]
        self.add(paper.scene_header(CRATE))

        # 1. the sample, and the catch: where each was found
        top = 5.0 * np.ceil(max(max(o["i_deg"], o["beta_deg"]) for o in objs) / 5.0)
        pl = plot.Plot([0, top], [0, top], np.arange(0, top + 1, 5), np.arange(0, top + 1, 5),
                       "sky latitude where it was found (degrees)",
                       "tilt of the orbit (degrees)", width=4.6, height=4.2,
                       centre=(-3.3, 0.6))
        forbid = Polygon(pl.p(0, 0), pl.p(top, top), pl.p(top, 0), stroke_width=0)
        forbid.set_fill(P.RED, opacity=0.14)
        forbid_l = lines(["impossible:", "found above", "its own tilt"], 17, P.RED, buff=0.06)
        forbid_l.move_to(pl.p(0.74 * top, 0.22 * top))
        dots = VGroup(*[Dot(pl.p(o["beta_deg"], o["i_deg"]), radius=0.08, color=P.GREEN)
                        .set_z_index(4) for o in objs])
        q_min, q_max = min(o["q_au"] for o in objs), max(o["q_au"] for o in objs)
        who = lines([f"{d['n_observed']} distant orbits that stay",
                     f"{q_min:.0f} to {q_max:.0f} AU from the Sun",
                     "at their closest"], 20, P.FG)
        catch = lines(["Surveys look near the", "planets' plane, so flat",
                       "orbits are found more easily."], 20, P.ORANGE)
        text = VGroup(who, catch).arrange(DOWN, buff=0.45, aligned_edge=LEFT)
        text.move_to([0.9, 0.7, 0], aligned_edge=LEFT)
        self.play(FadeIn(pl), run_time=0.8)
        cap = layout.say(self, "How tilted are the distant orbits, really?", hold=False)
        self.play(FadeIn(dots, lag_ratio=0.15), FadeIn(who), run_time=2.4)
        self.wait(0.6)
        cap = layout.say(self, "Surveys favour flat orbits. Weigh each one by where "
                         "it was found.", cap, hold=False)
        self.play(FadeIn(forbid), FadeIn(forbid_l), FadeIn(catch), run_time=1.0)
        self.play(Indicate(dots, color=P.GREEN, scale_factor=1.04), run_time=1.4)
        self.wait(1.2)

        # 2. testing one spread: do the dots follow the line?
        pl2 = plot.Plot([0, 1], [0, 1], [0, 0.5, 1], [0, 0.5, 1],
                        "expected if the guess is right", "what the objects give",
                        width=4.4, height=4.2, centre=(-3.3, 0.6))
        diag = DashedLine(pl2.p(0, 0), pl2.p(1, 1), color=P.SUBTLE, stroke_width=2.5)
        pts = pp_dots(pl2, d["probabilities_26"], P.RED)
        pts_best = pp_dots(pl2, d["probabilities_best"], P.GREEN)
        try_hot = lines([f"guess a spread of {w_hot:.0f}°:", "the dots sag off the line"],
                        20, P.RED)
        try_best = lines([f"guess {w_best:.0f}°:", "the dots follow it"], 20, P.GREEN)
        tries = VGroup(try_hot, try_best).arrange(DOWN, buff=0.6, aligned_edge=LEFT)
        tries.move_to([0.9, 0.7, 0], aligned_edge=LEFT)
        self.play(FadeOut(VGroup(pl, forbid, forbid_l, dots, text)), FadeIn(pl2),
                  Create(diag), run_time=0.9)
        cap = layout.say(self, "Guess the true spread of tilts. A right guess puts "
                         "dots on the line.", cap, hold=False)
        self.play(FadeIn(pts, lag_ratio=0.1), FadeIn(try_hot), run_time=2.2)
        self.wait(1.2)
        cap = layout.say(self, f"{w_hot:.0f}° is too wide. {w_best:.0f}° fits.", cap,
                         hold=False)
        self.play(Transform(pts, pts_best), FadeIn(try_best), run_time=2.4)
        self.wait(1.2)

        # 3. the scan over spreads
        sc = d["scan"]
        ws = np.array(sc["w_deg"])
        pv = np.array(sc["p_value"])
        w_end = float(ws[-1])
        p_top = 0.1 * np.ceil(pv.max() / 0.1)
        pl3 = plot.Plot([0, w_end], [0, p_top], np.arange(0, w_end + 1, 5),
                        np.arange(0, p_top + 0.01, 0.1), "guessed spread of tilts (degrees)",
                        "how well the guess fits", width=8.2, height=4.0,
                        centre=(-1.6, 0.55))
        one_sig = pl3.band(w_lo, w_hi, 0, p_top, P.GREEN, opacity=0.16)
        curve = pl3.curve(ws, pv, P.GREEN, stroke_width=4)
        best_l = lines([f"best fit {w_best:.0f}°", f"({w_lo:.0f}° to {w_hi:.0f}° allowed)"],
                       18, P.GREEN)
        best_l.next_to(pl3.p(w_hi, 0.85 * p_top), RIGHT, buff=0.2)
        hot = pl3.vline(w_hot, P.RED, y_to=0.5 * p_top, stroke_width=3)
        hot_l = lines([f"{w_hot:.0f}°: what a violent", "birth cluster leaves"], 18, P.RED)
        hot_l.next_to(pl3.p(w_hot, 0.5 * p_top), UP, buff=0.12, aligned_edge=LEFT)
        verdict = VGroup(
            layout.label(f"fit at {w_hot:.0f}°:", font_size=19, color=P.RED),
            layout.label(f"{d['p_at_26']:.4f}", font_size=28, color=P.RED, weight="BOLD"),
            layout.label(f"paper: {pub['p_reject_w26']:.4f}", font_size=19, color=P.FG),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT).move_to([3.6, 0.2, 0], aligned_edge=LEFT)
        self.play(FadeOut(VGroup(pl2, diag, pts, tries)), FadeIn(pl3), run_time=0.9)
        cap = layout.say(self, f"Try every spread from {ws[0]:.0f}° to {w_end:.0f}°. "
                         f"The best is {w_best:.0f}° (paper {pub['w_obs_deg']:.0f}°).",
                         cap, hold=False)
        self.play(Create(curve), run_time=2.4)
        self.play(FadeIn(one_sig), FadeIn(best_l), run_time=0.7)
        self.wait(0.6)
        cap = layout.say(self, f"A violent birth cluster would leave {w_hot:.0f}°. "
                         "That is ruled out.", cap, hold=False)
        self.play(Create(hot), FadeIn(hot_l), run_time=1.0)
        self.play(FadeIn(verdict), run_time=0.6)
        self.play(Indicate(verdict[1], color=P.RED, scale_factor=1.12), run_time=1.2)
        self.wait(0.8)

        # 4. can Planet Nine flatten a stirred population?
        hot_pop, cold_pop = d["cluster_influenced"], d["cluster_free"]
        t_end = d["t_myr"]
        th, wh = np.array(hot_pop["t_myr"]), np.array(hot_pop["w_deg"])
        tcd, wc = np.array(cold_pop["t_myr"]), np.array(cold_pop["w_deg"])
        w_top = 10.0 * np.ceil(wh.max() / 10.0)
        pl4 = plot.Plot([0, t_end], [0, w_top], np.arange(0, t_end + 1, 20),
                        np.arange(0, w_top + 1, 10), "time beside Planet Nine (million years)",
                        "spread of tilts (degrees)", width=6.6, height=4.1,
                        centre=(-2.7, 0.55))
        obs = pl4.band(0, t_end, w_lo, w_hi, P.GREEN, opacity=0.18)
        obs_l = layout.label(f"observed: {w_best:.0f}°", font_size=18, color=P.GREEN)
        obs_l.next_to(pl4.p(t_end, w_best), RIGHT, buff=0.2)
        l_hot = layout.label("violent start", font_size=19, color=P.RED, weight="BOLD")
        l_hot.next_to(pl4.p(0.03 * t_end, wh[0]), UP, buff=0.5, aligned_edge=LEFT)
        l_cold = layout.label("quiet start", font_size=19, color=P.TEAL, weight="BOLD")
        l_cold.next_to(pl4.p(0.03 * t_end, wc[0]), DOWN, buff=0.3, aligned_edge=LEFT)
        prog = ValueTracker(0.0)

        def partial(ts, w, col):
            def make():
                m = max(2, int(prog.get_value() * (len(ts) - 1)) + 1)
                return pl4.curve(ts[:m], w[:m], col, stroke_width=3.5)
            return always_redraw(make)

        c_hot, c_cold = partial(th, wh, P.RED), partial(tcd, wc, P.TEAL)
        f_hot, f_cold = pub["w_cluster_influenced_deg"], pub["w_cluster_free_deg"]
        paper_key = VGroup(
            layout.label(f"paper, after {pub['integration_gyr']:g} billion years:",
                         font_size=18, color=P.FG),
            layout.label(f"violent start: {f_hot[0]:g}° to {f_hot[1]:g}°", font_size=19,
                         color=P.RED),
            layout.label(f"quiet start: {f_cold[0]:g}° to {f_cold[1]:g}°", font_size=19,
                         color=P.TEAL),
        ).arrange(DOWN, buff=0.12, aligned_edge=LEFT)
        run_note = lines([f"here: {hot_pop['n_particles']} + {cold_pop['n_particles']} "
                          "orbits,", f"{t_end:.0f} million years"], 17, P.SUBTLE, buff=0.08)
        side = VGroup(paper_key, run_note).arrange(DOWN, buff=0.4, aligned_edge=LEFT)
        side.move_to([2.9, 1.7, 0], aligned_edge=LEFT)
        self.play(FadeOut(VGroup(pl3, one_sig, curve, best_l, hot, hot_l, verdict)),
                  FadeIn(pl4), FadeIn(obs), FadeIn(obs_l), run_time=0.9)
        self.add(c_hot, c_cold)
        cap = layout.say(self, "Could Planet Nine have flattened a stirred disk since? "
                         "Run both starts.", cap, hold=False)
        self.play(FadeIn(l_hot), FadeIn(l_cold), FadeIn(run_note), run_time=0.6)
        self.play(prog.animate.set_value(0.5), run_time=3.0, rate_func=linear)
        cap = layout.say(self, "It never flattens the stirred one. The quiet one stays "
                         "near what we see.", cap, hold=False)
        self.play(prog.animate.set_value(1.0), run_time=3.0, rate_func=linear)
        for m in (c_hot, c_cold):
            m.clear_updaters()
        self.play(FadeIn(paper_key), run_time=0.7)
        self.wait(1.8)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, f"Distant orbits are tilted only about {w_best:.0f}°: the birth cluster "
                  "was gentle.", settle=1.0)
