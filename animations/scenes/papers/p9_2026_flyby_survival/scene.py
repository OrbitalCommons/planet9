"""Dahlen, Edelman & Martin (2026): how often a passing field star ejects
Planet9, with the stellar sampling read from the first author's public code.

Data: anim.json -> papers -> p9-2026-flyby-survival (the crate's headline
setup, AUTHOR_CODE: all 1,050,040 flybys, archived; Fig. 3 in 100 AU bins;
rates and shares with their counting errors and the crate's 3-sigma verdict;
Table 1 and Gamma in closed form). The earlier assumed population and the
repository snapshot as it stands appear only as labelled asides.
"""
from manim import (DOWN, LEFT, UP, Create, Dot, FadeIn, FadeOut, GrowFromEdge, Indicate,
                   Line, Rectangle, Scene, VGroup)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-flyby-survival"


def pct(x, digits=2):
    return f"{100 * x:.{digits}f}%"


def verdict_colour(r):
    return P.GREEN if r["reproduced"] else P.RED


class FlybySurvival2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))

        # 1. Fig. 3: ejection chance against the star's closest approach to Planet9
        fig = [r for r in d["fig3"] if r["ejected_pct"] > 0]
        pl = Plot((0, 1000), (0.05, 20), [0, 250, 500, 750, 1000], [0.1, 1, 10],
                  "star's closest approach to Planet9 (AU)", "flybys that eject it (%)",
                  y_log=True, width=7.2, height=3.4, centre=(-1.6, 0.6))
        ours = pl.curve([r["d_au"] for r in fig], [r["ejected_pct"] for r in fig], P.ORANGE)
        theirs = VGroup(*[Dot(pl.p(r["d_au"], r["ejected_pct"]), radius=0.07, color=P.FG)
                          for r in d["fig3_published"]])
        pop = d["population"]
        scope = layout.label(
            f"all {d['n_flybys']:,} flybys, as in the paper; stars {pop['m_min']:g}–"
            f"{pop['m_max']:g} solar masses, {pop['v_min_kms']:g}–{pop['v_max_kms']:g} km/s, "
            f"{pop['label']}", font_size=17, color=P.SUBTLE).move_to([0, 2.85, 0])
        keys = VGroup(
            layout.label("orange: our flybys", font_size=17, color=P.ORANGE),
            layout.label("dots: paper's Fig. 3", font_size=17, color=P.FG),
        ).arrange(DOWN, buff=0.15, aligned_edge=LEFT).move_to([4.5, 1.9, 0])
        self.play(FadeIn(pl), FadeIn(scope), run_time=1)
        cap = layout.say(self, "Fly random stars past the Sun and count how often Planet9 is thrown out",
                         hold=False)
        self.play(Create(ours), FadeIn(keys[0]), run_time=3)
        self.wait(1.5)
        self.play(FadeIn(theirs), FadeIn(keys[1]), run_time=1)
        cap = layout.say(self, "With the stars from the first author's code, our curve runs close to the paper's",
                         cap)
        self.play(Indicate(theirs, color=P.FG), run_time=1)

        # 2. the rates, ours with counting error against the paper's
        rates = d["rates"]
        top = max(max(r["ours"] + r["sigma"], r["published"]) for r in rates) * 1.15
        x0, width, row_h = -2.6, 6.0, 1.15
        bars = VGroup()
        for j, r in enumerate(rates):
            y = 2.0 - row_h * j
            name = layout.label(r["label"], font_size=18).next_to([x0, y, 0], LEFT, buff=0.25)
            bar = Rectangle(width=width * r["ours"] / top, height=0.38, stroke_width=0)
            bar.set_fill(P.ORANGE, opacity=0.75).move_to([x0, y, 0], aligned_edge=LEFT)
            err = Line([x0 + width * (r["ours"] - r["sigma"]) / top, y, 0],
                       [x0 + width * (r["ours"] + r["sigma"]) / top, y, 0],
                       color=P.FG, stroke_width=2)
            tick = Line([x0 + width * r["published"] / top, y - 0.32, 0],
                        [x0 + width * r["published"] / top, y + 0.32, 0],
                        color=P.FG, stroke_width=4)
            nums = layout.label(f"{pct(r['ours'], 3)} ± {pct(r['sigma'], 3)}; paper "
                                f"{pct(r['published'], 3)}", font_size=17,
                                color=P.SUBTLE).next_to([x0, y - 0.25, 0], DOWN, buff=0.08,
                                                        aligned_edge=LEFT)
            nums.align_to(bar, LEFT)
            mark = "match" if r["reproduced"] else "miss"
            ratio = layout.label(f"{r['ratio']:.2f}× {mark}", font_size=20,
                                 color=verdict_colour(r), weight="BOLD"
                                 ).move_to([x0 + width + 1.0, y, 0])
            bars.add(VGroup(name, bar, err, tick, nums, ratio))
        tick_key = layout.label("white tick: the paper's rate; match = within 3σ counting noise",
                                font_size=17, color=P.SUBTLE).move_to([0.5, 2.85, 0])
        self.play(FadeOut(VGroup(pl, ours, theirs, keys, scope)), run_time=0.6)
        cap = layout.say(self, "Per flyby inside 1000 AU, the ejection rates land on the paper's",
                         cap, hold=False)
        self.play(*[GrowFromEdge(b[1], LEFT) for b in bars],
                  *[FadeIn(VGroup(b[0], b[2], b[3], b[4])) for b in bars], FadeIn(tick_key),
                  run_time=1.5)
        self.play(*[FadeIn(b[5], shift=LEFT * 0.2) for b in bars], run_time=0.8)
        self.wait(2.5)
        cap = layout.say(self, "The share of stars crossing the paper's ejection cross section does not",
                         cap, hold=False)
        self.play(Indicate(bars[-1], scale_factor=1.03, color=P.RED), run_time=1.5)
        self.wait(2.0)

        # 3. what does not reproduce, each ours against the paper's
        sh = {r["label"]: r for r in d["shares"]}
        t1 = next(r for r in d["table1"] if r["d_au"] == 1000.0)
        rows = [
            ("cross-section flybys ending in a clean ejection (Table 2)",
             pct(sh["cross-section success"]["ours"], 1),
             pct(sh["cross-section success"]["published"], 1)),
            ("P9 / Solar / Hybrid clean ejections (Table 3)",
             " / ".join(f"{100 * sh[k]['ours']:.1f}" for k in
                        ("P9-type clean ejections", "Solar-type clean ejections",
                         "Hybrid-type clean ejections")) + "%",
             " / ".join(f"{100 * sh[k]['published']:.1f}" for k in
                        ("P9-type clean ejections", "Solar-type clean ejections",
                         "Hybrid-type clean ejections")) + "%"),
            ("flybys within 1000 AU in 4.5 Gyr (Table 1)", f"{t1['ours']:.3f}",
             f"{t1['published']:g}"),
            ("cross-section rate Γ (Eq. 10, per yr)", f"{d['gamma_per_yr']:.3g}",
             f"{d['published_gamma_per_yr']:.3g}"),
            ("clean ejections that break Pluto's resonance",
             f"{d['n_clean_resonance_broken']:,} ({pct(d['clean_resonance_broken_frac'], 1)})",
             f"{d['published_clean_resonance_broken']}"),
        ]
        head = VGroup(layout.label("ours", font_size=17, color=P.ORANGE, weight="BOLD"),
                      layout.label("paper", font_size=17, color=P.FG, weight="BOLD"))
        head[0].move_to([2.6, 2.3, 0])
        head[1].move_to([5.0, 2.3, 0])
        table = VGroup(head)
        for j, (what, o, p) in enumerate(rows):
            y = 1.75 - 0.62 * j
            table.add(VGroup(
                layout.label(what, font_size=17).move_to([-3.0, y, 0]),
                layout.label(o, font_size=17, color=P.RED).move_to([2.6, y, 0]),
                layout.label(p, font_size=17, color=P.FG).move_to([5.0, y, 0]),
            ))
        self.play(FadeOut(bars), FadeOut(tick_key), run_time=0.6)
        cap = layout.say(self, "Its tables of how ejections happen, Table 1 and Γ do not reproduce",
                         cap, hold=False)
        self.play(FadeIn(table[0]), *[FadeIn(r, shift=UP * 0.1) for r in table[1:]],
                  run_time=1.5)
        self.wait(3.5)

        # 4. labelled asides: the earlier assumption, and the repository as it stands
        a, s = d["assumed_stated"], d["snapshot"]
        aside = VGroup(
            layout.label(f"aside, our earlier ASSUMED stars (0.1–{a['m_max']:g} solar masses): "
                         f"{a['ejection_ratio']:.2f}× the paper's ejections",
                         font_size=17, color=P.TEAL),
            layout.label(f"aside, the author's code as it stands (15,000 yr runs): "
                         f"{s['clean']:.0f} clean ejections; its notebook: {s['notebook_clean']:.0f}",
                         font_size=17, color=P.TEAL),
        ).arrange(DOWN, buff=0.14).move_to([0, -1.75, 0])
        cap = layout.say(self, "Our earlier guess at the stars ejected far too often; the code matches its notebook",
                         cap, hold=False)
        self.play(FadeIn(aside, shift=UP * 0.1), run_time=0.8)
        self.wait(3.5)
        self.play(FadeOut(cap), FadeOut(aside), FadeOut(table), run_time=0.4)
        layout.show_takeaway(
            self, f"Ejections per flyby: {pct(d['ejection_rate'], 3)}; paper: "
            f"{pct(d['published_ejection_rate'], 3)}, within counting noise.", settle=1)
