"""Cáceres & Gomes (2018) -- the case for a low-perihelion Planet Nine.

The favoured Planet Nine kept its perihelion q9 = a9 (1 - e9) at 200-400 AU,
far outside the clustered TNOs. Cáceres & Gomes lowered it to 60-100 AU and
found tighter angular clustering. The reproduction keeps a9 fixed and raises
e9, so only q9 changes, and measures how widely a test TNO's perihelion
direction can swing inside Planet Nine's secular well (the half-width of the
libration island). The width is a spread, not a direction: this single-planet
secular model does not by itself fix the observed anti-alignment. Reproduced
in p9-2018-low-perihelion; the sweeps, the spreads and the real TNO orbits are
the crate's own (anim.json -> papers -> p9-2018-low-perihelion). The paper's
viable perihelion is read from the paper export.
"""
import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    AnnularSector,
    Circle,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    Line,
    Rectangle,
    Scene,
    ValueTracker,
    VGroup,
    always_redraw,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, paper, widgets

CRATE = "p9-2018-low-perihelion"

SUN_POS = np.array([-4.55, 1.0, 0.0])
AU_SCALE = 0.0023          # scene units per AU in the top view
PLOT_CENTRE = np.array([2.75, 0.3, 0.0])
DOWNWARD = -np.pi / 2      # P9's perihelion points down the column
Q_AXIS = (50, 300, 50)     # plotted range of Planet Nine's perihelion, AU
W_AXIS = (0, 110, 20)      # plotted range of the swing, degrees


def track(rows):
    """(q9, half-width) arrays sorted by increasing q9."""
    q = np.array([r["q9_au"] for r in rows])
    w = np.array([r["half_width_deg"] for r in rows])
    order = np.argsort(q)
    return q[order], w[order]


class LowPerihelion2018(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        a9 = d["a9_au"]
        e_lo, e_hi = d["e9_range"]
        q700, w700 = track(d["track_700"])
        q1500, w1500 = track(d["track_1500"])
        pick_q = d["published_viable_q9_au"]
        self.add(paper.scene_header(CRATE))

        # 1. the real clustered TNOs and the canonical Planet Nine, seen from above
        turn = DOWNWARD - np.radians(d["p9_varpi_deg"])
        s = AU_SCALE
        etnos = VGroup(*[
            orbits.ellipse_orbit(o["a"] * s, o["e"], color=P.GREEN,
                                 varpi=np.radians(o["varpi_deg"]) + turn,
                                 stroke_width=1.6, opacity=0.85)
            for o in d["etnos"]])
        # Fit every reference ellipse inside the left panel. FE72 extends far
        # beyond the former sample; keep one common AU scale for P9 and TNOs.
        fit = min(1.0,
                  (SUN_POS[0] + 6.8) / max(1e-6, -etnos.get_left()[0]),
                  (-2.0 - SUN_POS[0]) / max(1e-6, etnos.get_right()[0]),
                  (2.8 - SUN_POS[1]) / max(1e-6, etnos.get_top()[1]),
                  (SUN_POS[1] + 2.2) / max(1e-6, -etnos.get_bottom()[1]))
        s *= fit
        etnos.scale(fit, about_point=np.zeros(3)).shift(SUN_POS)
        nep = Circle(radius=dataio.body("Neptune")["a_au"] * s, color=P.FG,
                     stroke_width=1.2).move_to(SUN_POS)
        sun = orbits.sun(radius=0.045).move_to(SUN_POS)
        etno_lab = layout.label(f"{len(d['etnos'])} reference orbits", font_size=16,
                                color=P.GREEN)
        etno_lab.move_to([SUN_POS[0] - 0.3, -2.45, 0])
        self.play(FadeIn(sun), Create(nep), run_time=0.6)
        cap = layout.say(self, f"{len(d['etnos'])} reference orbits, seen from above. "
                         "They lean the same way.", hold=False)
        self.play(Create(etnos, lag_ratio=0.1), FadeIn(etno_lab), run_time=2.4)
        self.wait(0.8)

        e9 = ValueTracker(e_lo)

        def q9():
            return a9 * (1.0 - e9.get_value())

        p9_orbit = always_redraw(lambda: orbits.ellipse_orbit(
            a9 * s, e9.get_value(), color=P.BLUE, stroke_width=3,
            varpi=DOWNWARD).shift(SUN_POS))

        def peri_pos():
            return SUN_POS + np.array([0, -q9() * s, 0])

        peri = always_redraw(lambda: Dot(peri_pos(), radius=0.07, color=P.BLUE))

        def q_tag():
            lab = layout.label(f"closest: {q9():.0f} AU", font_size=17, color=P.BLUE,
                               weight="BOLD")
            lab.move_to(peri_pos() + np.array([2.05, 0, 0]))
            lead = DashedLine(peri_pos() + np.array([0.1, 0, 0]),
                              lab.get_left() + np.array([-0.08, 0, 0]),
                              color=P.BLUE, stroke_width=1.5)
            return VGroup(lead, lab)

        q_lab = always_redraw(q_tag)
        p9_lab = layout.label("Planet9's orbit", font_size=17, color=P.BLUE, weight="BOLD")
        p9_lab.move_to(np.array([SUN_POS[0] + 2.1, 2.35, 0]))
        self.play(Create(p9_orbit), FadeIn(p9_lab), run_time=1.2)
        cap = layout.say(
            self, f"The favoured Planet9 keeps its distance: never closer than "
            f"{q9():.0f} AU.", cap, hold=False)
        self.play(FadeIn(peri), FadeIn(q_lab), run_time=0.8)
        self.wait(2.0)

        # 2. the measure: how far a TNO's perihelion direction can swing
        ax, labels = widgets.labeled_axes(
            list(Q_AXIS), list(W_AXIS),
            x_label="Planet9's closest approach to the Sun (AU)",
            numbers=True, x_length=6.2, y_length=4.3, shift_down=0, font_size=22)
        labels.add(layout.label("swing of a trapped orbit (± degrees)", font_size=17, color=P.FG)
                   .rotate(np.pi / 2).next_to(ax, LEFT, buff=0.15))
        VGroup(ax, labels).move_to(PLOT_CENTRE)
        curve700 = widgets.curve(ax, q700, w700, color=P.BLUE)
        lab700 = layout.label(f"Planet9 at {a9:.0f} AU", font_size=16, color=P.BLUE)
        lab700.next_to(ax.c2p(q700[-1], w700[-1]), DOWN, buff=0.5).align_to(ax, RIGHT)

        def fan():
            w = float(np.interp(q9(), q700, w700))
            apex = ax.c2p(100, 72)
            wedge = AnnularSector(inner_radius=0, outer_radius=1.0, angle=np.radians(2 * w),
                                  start_angle=np.radians(90 - w), color=P.GREEN,
                                  fill_opacity=0.25, stroke_width=0).move_arc_center_to(apex)
            spine = Line(apex, apex + 1.0 * UP, color=P.GREEN, stroke_width=2)
            txt = layout.label(f"±{w:.0f}°", font_size=19, color=P.GREEN, weight="BOLD")
            txt.next_to(apex, DOWN, buff=0.1)
            return VGroup(wedge, spine, txt)

        fan_m = always_redraw(fan)
        mark = always_redraw(lambda: Dot(ax.c2p(q9(), float(np.interp(q9(), q700, w700))),
                                         radius=0.08, color=P.BLUE))
        self.play(Create(ax), FadeIn(labels), FadeIn(mark), run_time=1.0)
        cap = layout.say(self, "Its pull traps the direction of each orbit inside a wedge.",
                         cap, hold=False)
        self.play(FadeIn(fan_m), run_time=0.8)
        self.wait(2.0)

        # 3. lower the perihelion: the wedge closes
        cap = layout.say(
            self, f"Stretch its orbit until it dips to {q700[0]:.0f} AU. The wedge narrows.",
            cap, hold=False)
        self.play(Create(curve700), e9.animate.set_value(e_hi), run_time=6.0)
        self.play(FadeIn(lab700), run_time=0.5)
        self.wait(0.6)

        # 4. the paper's wider planet and the boundary of the model grid
        floor = d["q9_floor_au"]
        curve1500 = widgets.curve(ax, q1500, w1500, color=P.TEAL)
        lab1500 = layout.label(f"Planet9 at {d['wide_a9_au']:.0f} AU", font_size=16,
                               color=P.TEAL)
        lab1500.next_to(ax.c2p(q1500[-1], w1500[-1]), UP, buff=0.12).align_to(ax, RIGHT)
        wreck = Rectangle(width=ax.c2p(floor, 0)[0] - ax.c2p(Q_AXIS[0], 0)[0],
                          height=ax.c2p(0, W_AXIS[1])[1] - ax.c2p(0, 0)[1],
                          stroke_width=0).set_fill(P.SUBTLE, opacity=0.18)
        wreck.move_to(ax.c2p(0.5 * (Q_AXIS[0] + floor), 0.5 * W_AXIS[1]))
        wreck_lab = layout.label(f"below {floor:.0f} AU:\noutside this model grid",
                                 font_size=16, color=P.SUBTLE)
        wreck_lab.next_to(ax.c2p(floor, 102), RIGHT, buff=0.1)
        w_pick = float(np.interp(pick_q, q1500, w1500))
        pick = Dot(ax.c2p(pick_q, w_pick), radius=0.08, color=P.TEAL)
        pick_line = DashedLine(ax.c2p(pick_q, 0), ax.c2p(pick_q, w_pick), color=P.TEAL,
                               stroke_width=2)
        pick_lab = layout.label(f"paper: viable case\n{pick_q:.0f} AU", font_size=16,
                                color=P.TEAL)
        pick_lab.next_to(ax.c2p(pick_q, 36), RIGHT, buff=0.1)
        self.play(FadeOut(fan_m), run_time=0.3)
        cap = layout.say(
            self, f"The paper's wider orbit, a = {d['wide_a9_au']:.0f} AU, "
            "shows the same trend.", cap, hold=False)
        self.play(Create(curve1500), FadeIn(lab1500), run_time=1.8)
        self.wait(1.0)
        cap = layout.say(
            self, f"The paper finds {pick_q:.0f} AU viable, not uniquely preferred.",
            cap, hold=False)
        self.play(FadeIn(wreck), FadeIn(wreck_lab), run_time=0.8)
        self.play(Create(pick_line), FadeIn(pick), FadeIn(pick_lab), run_time=1.0)
        self.wait(1.6)

        tally = paper.result_readout(
            f"swing, closest approach {q700[-1]:.0f} → {q700[0]:.0f} AU",
            f"±{d['half_width_canonical_deg']:.0f}° → ±{d['half_width_low_deg']:.0f}°",
            color=P.GREEN).scale(0.8)
        tally[1][0].set_color(P.FG)
        tally.move_to(ax.c2p(228, 15))
        cap = layout.say(
            self, f"Dipping closer narrows the swing by {100 * d['narrowing']:.0f}%: "
            "a tighter cluster.", cap, hold=False)
        self.play(FadeIn(tally, shift=UP * 0.1), run_time=0.6)
        self.wait(2.6)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "A Planet9 that dips closer in bunches distant orbits more tightly.",
            settle=1.0)
