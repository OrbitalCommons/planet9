"""Lykawka, Bernardinelli & Horner (2026): a distant Earth-class planet
(Planet X2) against a control with no planet, integrated directly.

Data: anim.json -> papers -> p9-2026-earth-class (16 particles per model for
100 Myr with Neptune and Planet X2 as massive bodies). The paper's Table 2 is
at 4.5 Gyr, so its numbers appear only as labelled context, never as a test.
"""
from manim import (DOWN, LEFT, RIGHT, UP, Create, Dot, FadeIn, FadeOut, Indicate,
                   Scene, Star, VGroup)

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

        # 2. Table 2 shares at 100 Myr here, beside the paper's 4.5 Gyr values
        self.play(FadeOut(VGroup(left[0], left[1], left[2], right[0], right[1], right[2], star,
                                 key, scope)),
                  FadeOut(left[3]), FadeOut(right[3]), run_time=0.6)
        gyr = d["paper_t_myr"] / 1000
        heads = VGroup(*[layout.label(t, font_size=17, color=c) for t, c in (
            ("model", P.FG), ("bodies", P.FG), ("detached", P.TEAL),
            (f"extreme, {d['t_myr']:.0f} Myr", P.GREEN), (f"paper, {gyr:g} Gyr", P.SUBTLE))])
        xs = [-4.6, -2.2, -0.6, 1.5, 4.2]
        for h, x in zip(heads, xs):
            h.move_to([x, 2.6, 0])
        rows = VGroup()
        for j, m in enumerate(d["models"]):
            y = 2.0 - 0.62 * j
            name = m["label"] if m["planet"] else "no planet"
            cells = [name, f"{m['n']}", f"{m['n_detached']}",
                     f"{m['f_ext']:.0%}", f"{m['published']['f_ext']:.1%}"]
            cols = [P.FG, P.FG, P.TEAL, P.GREEN, P.SUBTLE]
            rows.add(VGroup(*[layout.label(c, font_size=18, color=col).move_to([x, y, 0])
                              for c, col, x in zip(cells, cols, xs)]))
        cap = layout.say(self, f"The paper's table is for {gyr:g} billion years, so these columns are not a test",
                         cap, hold=False)
        self.play(FadeIn(heads), FadeIn(rows, lag_ratio=0.15), run_time=2)
        self.wait(2.5)
        note = layout.label(f"the crate's separate {gyr:g} Gyr run misses the 2 Earth-mass rows; "
                            "its matches rest on a few objects", font_size=17,
                            color=P.SUBTLE).move_to([0, -1.4, 0])
        cap = layout.say(self, "With so few bodies, one object moves a share by several points", cap,
                         hold=False)
        self.play(FadeIn(note), *[Indicate(r[3], color=P.GREEN) for r in rows], run_time=1.5)
        self.wait(2.5)
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(
            self, f"PX2 #7 extreme share: {d['px2_7_f_ext']:.0%} after {d['t_myr']:.0f} Myr; "
            f"paper: {d['published_px2_7_f_ext']:.0%} after {gyr:g} Gyr.", settle=1)
