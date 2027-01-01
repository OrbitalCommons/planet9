"""Lykawka, Bernardinelli & Horner (2026): a distant Earth-class planet
(Planet X2) against a control with no planet, integrated directly.

Data: anim.json -> papers -> p9-2026-earth-class. The opening panels are the
first 16 particles per model for 100 Myr (Neptune and Planet X2 as massive
bodies), an early picture only. The graded number is PX2 #7's extreme-orbit
share after the paper's 4.5 Gyr (56 particles, `px2_7`), shown with its 95%
Clopper-Pearson interval against Table 2; the other Table 2 columns from the
same run are context.
"""
from manim import (DOWN, LEFT, RIGHT, UP, Create, Dot, FadeIn, FadeOut, GrowFromCenter,
                   Indicate, Line, Scene, Star, VGroup)

import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-earth-class"
A_RANGE = (50, 1200)
Q_RANGE = (18, 260)


def panel(model, centre, title):
    pl = Plot(A_RANGE, Q_RANGE, [50, 100, 300, 1000], [20, 50, 100, 200],
              "semi-major axis (AU)", "perihelion (AU)", x_log=True, y_log=True,
              width=4.6, height=2.9, centre=centre)
    band = pl.band(A_RANGE[0], A_RANGE[1], 40, Q_RANGE[1], P.TEAL, opacity=0.1)
    head = layout.label(title, font_size=18, color=P.FG)
    head.move_to([centre[0], pl.p(A_RANGE[0], Q_RANGE[1])[1] + 0.25, 0])
    start = VGroup()
    lifted = VGroup()
    moves = []
    for o in model["orbits"]:
        dot = Dot(pl.p(o["a0"], o["q0"]), radius=0.045, color=P.GREEN)
        start.add(dot)
        if o["a"] is None or not pl.inside(o["a"], o["q"]):
            moves.append(FadeOut(dot))
        else:
            col = P.SUBTLE if o["resonant"] else (P.TEAL if o["q"] > 40 else P.GREEN)
            moves.append(dot.animate.move_to(pl.p(o["a"], o["q"])).set_color(col))
            if col == P.TEAL:
                lifted.add(dot)
    return pl, band, head, start, moves, lifted


class EarthClass2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        models = {m["label"]: m for m in d["models"]}
        control, px = models["Control-GM"], models["PX2 #7"]
        planet = px["planet"]

        # 1. the same disk with and without the distant planet
        left = panel(control, (-3.3, 0.55), "no extra planet")
        right = panel(px, (3.5, 0.55),
                      f"Planet X2: {planet['mass_earth']:g} Earth masses, "
                      f"perihelion {planet['q_au']:g} AU")
        star = Star(n=5, outer_radius=0.13, color=P.BLUE, fill_opacity=1)
        star.move_to(right[0].p(planet["a_au"], planet["q_au"]))
        scope = layout.label(
            f"{d['n_particles']} bodies per model, followed {d['t_myr']:.0f} million years; "
            f"the paper runs {d['paper_t_myr'] / 1000:g} billion", font_size=18,
            color=P.SUBTLE).move_to([0, 2.95, 0])
        self.play(FadeIn(VGroup(left[0], left[1], left[2], right[0], right[1], right[2])),
                  FadeIn(scope), run_time=1)
        cap = layout.say(self, "Start a scattered disk just beyond Neptune, once with and once without Planet X2",
                         hold=False)
        self.play(FadeIn(left[3]), FadeIn(right[3]), FadeIn(star), run_time=1.5)
        self.wait(2.5)
        cap = layout.say(self, "Neptune scatters the low-perihelion bodies; many are lost", cap,
                         hold=False)
        self.play(*left[4], *right[4], run_time=3.5)
        key = layout.label("teal: detached, perihelion above 40 AU; grey: held in a Neptune resonance",
                           font_size=17, color=P.SUBTLE).move_to([0, -1.85, 0])
        self.play(FadeIn(key), run_time=0.6)
        cap = layout.say(self, "Only the distant planet has begun lifting perihelia clear of Neptune", cap,
                         hold=False)
        self.play(*[Indicate(dot, scale_factor=1.8, color=P.TEAL) for dot in [*left[5], *right[5]]],
                  run_time=1.5)
        self.wait(2.0)

        # 2. PX2 #7 over the paper's full 4.5 Gyr: the extreme share, graded
        # by whether the paper's value lies in our 95% interval
        self.play(FadeOut(VGroup(left[0], left[1], left[2], right[0], right[1], right[2], star,
                                 key, scope)),
                  FadeOut(left[3]), FadeOut(right[3]), run_time=0.6)
        r7 = d["px2_7"]
        pub = r7["published"]
        gyr = r7["t_myr"] / 1000
        lo, hi = r7["f_ext_ci95"]
        inside = d["comparison"]["within"]
        head = layout.label(
            f"PX2 #7 for the paper's full {gyr:g} billion years: {r7['n_particles']} bodies, "
            f"{r7['n']} left in the table's range", font_size=18, color=P.FG).move_to([0, 2.75, 0])
        x0, x1, y_line = -5.0, 5.0, 1.45

        def at(f):
            return [x0 + (x1 - x0) * f, y_line, 0]

        axis = VGroup(Line(at(0), at(1), color=P.MUTED, stroke_width=2))
        for f in (0, 0.25, 0.5, 0.75, 1.0):
            axis.add(Line(at(f), [at(f)[0], y_line - 0.08, 0], color=P.MUTED, stroke_width=1.5),
                     layout.label(f"{f:.0%}", font_size=17, color=P.SUBTLE)
                     .move_to([at(f)[0], y_line - 0.32, 0]))
        axis_name = layout.label("share of objects on extreme orbits", font_size=17,
                                 color=P.SUBTLE).move_to([0, y_line - 0.72, 0])
        bar = Line(at(lo), at(hi), color=P.GREEN, stroke_width=10)
        dot = Dot(at(r7["f_ext"]), radius=0.1, color=P.GREEN)
        ours = layout.label(
            f"ours: {r7['f_ext']:.0%} ({r7['n_ext']} of {r7['n']}), 95% interval {lo:.0%}-{hi:.0%}",
            font_size=18, color=P.GREEN)
        ours.move_to([at((lo + hi) / 2)[0], y_line + 0.45, 0])
        tick = Line([at(pub["f_ext"])[0], y_line - 0.2, 0], [at(pub["f_ext"])[0], y_line + 0.9, 0],
                    color=P.FG, stroke_width=3)
        paper_lab = layout.label(f"paper: {pub['f_ext']:.1%}", font_size=18, color=P.SUBTLE)
        paper_lab.next_to(tick.get_top(), RIGHT, buff=0.12)
        self.play(FadeIn(head), FadeIn(axis), FadeIn(axis_name), run_time=0.8)
        cap = layout.say(self, f"The crate also ran PX2 #7 for the paper's full {gyr:g} billion years",
                         cap, hold=False)
        self.play(GrowFromCenter(bar), FadeIn(dot), FadeIn(ours), run_time=1.5)
        self.wait(2.0)
        cap = layout.say(self, f"With only {layout.count_word(r7['n'])} objects, the share is known "
                         "only to within this interval", cap, hold=False)
        self.play(Indicate(bar, color=P.GREEN, scale_factor=1.05), run_time=1.2)
        self.wait(1.5)
        verdict = ("The paper's value lies outside it: a real miss, not counting noise"
                   if not inside else "The paper's value lies inside it: no miss at this count")
        cap = layout.say(self, verdict, cap, hold=False)
        self.play(Create(tick), FadeIn(paper_lab), run_time=1.2)
        self.wait(2.0)

        # Context from the same run: the other Table 2 columns, not graded
        n_hi = round(r7["f_hi"] * r7["n"])
        n_s30 = round(r7["f_s_i30"] * r7["n_sednoids"]) if r7["f_s_i30"] is not None else 0
        ratio = (f"{r7['n_scattered']} to {r7['n_detached']}" if r7["r_sca_det"] is None else
                 f"{r7['n_scattered']} to {r7['n_detached']} = {r7['r_sca_det']:.1f}")
        table = [
            ("same run, context only", "ours", "paper", P.SUBTLE),
            ("scattered to detached", ratio, f"{pub['r_sca_det']:.2f}", P.FG),
            ("high-inclination share", f"{n_hi} of {r7['n']}", f"{pub['f_hi']:.1%}", P.FG),
            ("Sednoids below 30°", f"{n_s30} of {r7['n_sednoids']}", f"{pub['f_s_i30']:.1%}", P.FG),
        ]
        xs = [-3.2, 1.0, 3.9]
        rows = VGroup()
        for j, (name, o, p, col) in enumerate(table):
            y = 0.15 - 0.58 * j
            rows.add(VGroup(layout.label(name, font_size=18, color=col).move_to([xs[0], y, 0]),
                            layout.label(o, font_size=18, color=P.GREEN if j else P.SUBTLE)
                            .move_to([xs[1], y, 0]),
                            layout.label(p, font_size=18, color=P.SUBTLE).move_to([xs[2], y, 0])))
        cap = layout.say(self, "The other columns come from the same few objects, so they are context",
                         cap, hold=False)
        self.play(FadeIn(rows, lag_ratio=0.2), run_time=1.6)
        self.wait(3.0)
        self.play(FadeOut(cap), run_time=0.3)
        side = "outside" if not inside else "inside"
        layout.show_takeaway(
            self, f"PX2 #7 extreme share after {gyr:g} Gyr: {r7['f_ext']:.0%} "
            f"(95%: {lo:.0%}-{hi:.0%}); paper: {pub['f_ext']:.1%}, {side}.", settle=1)
