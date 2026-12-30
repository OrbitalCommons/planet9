"""Act-closing trend scenes: one quantity the whole literature argues about,
followed through every paper that moved it.

Scenes: ClusteringSeeSaw (after Act I), OrbitDrift (after Act II),
ExclusionStaircase (after Act IV).

Each scene replays a gauge track of the ledger (``clustering``, ``orbit``,
``excluded``) in publication order, so every value on screen is the one the
paper's own reproduction crate exported and the paper's Adds beat already
showed. Nothing is computed here beyond counting and formatting.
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
    GrowFromCenter,
    Indicate,
    LaggedStart,
    Line,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, ledger, orbits, timing
from p9_manim.plot import Plot


def _track(name):
    """Ledger entries carrying a payload on ``name``, oldest first."""
    return [e for e in ledger.entries() if e.get(name)]


def _year_ticks(y0, y1):
    return list(range(y0, y1 + 1, 2 if y1 - y0 > 6 else 1))


class ClusteringSeeSaw(Scene):
    """Every significance claimed for the apsidal clustering, in date order:
    the discovery camp in green, the bias critiques in red."""

    def construct(self):
        claims = _track("clustering")
        self.add(layout.scene_title("ACT I", "The see-saw: how significant is the clustering?"))
        y0, y1 = ledger.span()
        plot = Plot((y0, y1), (0, 5), _year_ticks(y0, y1), range(0, 6),
                    "arXiv posting date", "significance of the clustering",
                    height=4.4, centre=(0.35, 0.45), y_fmt="{:g}σ")
        self.play(FadeIn(plot), run_time=0.8)
        cap = layout.say(self, "Green dots find the alignment real. "
                               "Red dots find survey bias can explain it.", hold=False)

        def is_pro(e):
            return e["clustering"].get("stance", "pro") == "pro"

        def colour(e):
            return P.GREEN if is_pro(e) else P.RED

        # Each camp is joined to its own previous verdict, so the two trends
        # read separately. Every dot and joining line is laid out first, so a
        # label can keep clear of the lines drawn after it as well as before.
        dots = [Dot(plot.p(e["t"], float(e["clustering"]["sigma"])), radius=0.1,
                    color=colour(e)).set_z_index(3) for e in claims]
        joins, last = [], {}
        for e, dot in zip(claims, dots):
            prev = last.get(colour(e))
            joins.append(None if prev is None else
                         Line(prev, dot.get_center(), color=colour(e), stroke_width=2.2)
                         .set_stroke(opacity=0.55))
            last[colour(e)] = dot.get_center()
        # Lines enter the collision test as a chain of small dots along them.
        line_pts = VGroup(*[Dot(j.point_from_proportion(s), radius=0.02)
                            for j in joins if j is not None for s in np.linspace(0, 1, 24)])
        placed = VGroup(*dots)
        labels = []
        for e, dot in zip(claims, dots):
            pay = e["clustering"]
            lab = layout.label(f"{pay['label']}  {float(pay['sigma']):.1f}σ", font_size=16,
                               color=colour(e))
            # Take the first side of the dot where the label clears every dot,
            # line and label, and stays inside the plot, clear of both axes;
            # failing that, the first side clear of everything but the (faint) lines.
            sides = (UP + RIGHT, UP, RIGHT, DOWN + RIGHT, LEFT, UP + LEFT, DOWN)
            for avoid_lines, side in [(a, s) for a in (True, False) for s in sides]:
                lab.next_to(dot, side, buff=0.12)
                if (not _collides(lab, placed)
                        and not (avoid_lines and _collides(lab, line_pts, pad=0.04))
                        and lab.get_bottom()[1] > plot.bottom + 0.15
                        and lab.get_left()[0] > plot.left + 0.15
                        and lab.get_right()[0] < 6.8):
                    break
            placed.add(lab)
            labels.append(lab)

        for dot, join, lab in zip(dots, joins, labels):
            anims = [GrowFromCenter(dot), FadeIn(lab)]
            if join is not None:
                anims.insert(0, Create(join))
            self.play(*anims, run_time=0.7)
            self.wait(0.5)

        pro = [float(e["clustering"]["sigma"]) for e in claims if is_pro(e)]
        con = [float(e["clustering"]["sigma"]) for e in claims if not is_pro(e)]
        pro_dots = [d for e, d in zip(claims, dots) if is_pro(e)]
        con_dots = [d for e, d in zip(claims, dots) if not is_pro(e)]
        moved = "fallen" if pro[-1] < pro[0] else "risen"
        cap = layout.say(self, f"The discoverers' own number has {moved} "
                               f"from {pro[0]:.1f}σ to {pro[-1]:.1f}σ.", cap, hold=False)
        self.play(LaggedStart(*[Indicate(d, scale_factor=1.8, color=P.GREEN) for d in pro_dots],
                              lag_ratio=0.35), run_time=2.4)
        timing.hold_to_read(self, cap, settle=0.3)
        cap = layout.say(self, f"These red analyses find no more "
                               f"than {max(con):.1f}σ.", cap, hold=False)
        self.play(LaggedStart(*[Indicate(d, scale_factor=1.8, color=P.RED) for d in con_dots],
                              lag_ratio=0.35), run_time=2.4)
        timing.hold_to_read(self, cap, settle=0.3)
        self.play(FadeOut(cap), run_time=0.4)
        layout.show_takeaway(
            self, f"{len(pro)} analyses find the alignment, {len(con)} find bias enough: "
                  "the question is still open.", settle=1.0)


def _collides(mob, others, pad=0.12):
    for o in others:
        if (mob.get_left()[0] < o.get_right()[0] + pad and o.get_left()[0] < mob.get_right()[0] + pad
                and mob.get_bottom()[1] < o.get_top()[1] + pad
                and o.get_bottom()[1] < mob.get_top()[1] + pad):
            return True
    return False


class OrbitDrift(Scene):
    """Representative proposed Planet Nine orbits, drawn top-down to
    one scale in date order."""

    def construct(self):
        fits = []
        for e in _track("orbit"):
            o = e["orbit"]
            shape = (float(o["mass"]), float(o["a"]), float(o["e"]))
            if not fits or fits[-1][1] != shape:
                fits.append((e, shape))
        self.add(layout.scene_title("ACT II", "Where should it be? Proposed orbits through time"))

        # Perihelion points left: an orbit spans x in [-q, Q] and y in [-b, b].
        q = max(a * (1 - e) for _, (_, a, e) in fits)
        big_q = max(a * (1 + e) for _, (_, a, e) in fits)
        b = max(a * np.sqrt(1 - e * e) for _, (_, a, e) in fits)
        box_w, box_h = 8.2, 4.9
        scale = min(box_w / (q + big_q), box_h / (2 * b))
        sun_at = np.array([-6.6 + q * scale, 0.35, 0.0])

        sun = orbits.sun(radius=0.05).move_to(sun_at)
        nep_a = dataio.body("Neptune")["a_au"]
        nep = orbits.ellipse_orbit(nep_a * scale, 0.0, color=P.FG, stroke_width=1.2).shift(sun_at)
        bar_au = 500.0
        bar_from = np.array([-6.6, -2.35, 0.0])
        bar = Line(bar_from, bar_from + RIGHT * bar_au * scale, color=P.MUTED, stroke_width=2)
        bar_lab = layout.label(f"{bar_au:.0f} AU.  The small ring is Neptune's orbit.",
                               font_size=16, color=P.SUBTLE)
        bar_lab.next_to(bar, RIGHT, buff=0.15)
        self.play(FadeIn(sun), Create(nep), FadeIn(bar), FadeIn(bar_lab), run_time=0.9)
        cap = layout.say(self, "Proposed orbits share one scale, "
                               "closest approach to the Sun on the left.", hold=False)

        # One row per proposal, stacked down the right of the stage and kept clear
        # of the frame edge.
        curves, rows = [], VGroup()
        for k, (e, (mass, a, ecc)) in enumerate(fits):
            curves.append(orbits.ellipse_orbit(a * scale, ecc, color=P.BLUE, varpi=np.pi,
                                               stroke_width=3.0).shift(sun_at))
            who = layout.label(f"{ledger.date_label(e)}  {e['cite']}", font_size=16, color=P.FG)
            what = layout.label(f"{mass:.1f} M⊕   a = {a:.0f} AU   e = {ecc:.2f}", font_size=16,
                                color=P.BLUE)
            row = VGroup(who, what).arrange(DOWN, buff=0.07, aligned_edge=LEFT)
            row.move_to([2.1, 2.95 - 0.7 * k, 0], aligned_edge=UP + LEFT)
            rows.add(row)
        rows.shift(LEFT * max(0.0, rows.get_right()[0] - 6.75))

        for k, (curve, row) in enumerate(zip(curves, rows)):
            anims = [Create(curve), FadeIn(row, shift=LEFT * 0.1)]
            if k:
                anims.append(curves[k - 1].animate.set_stroke(P.MUTED, width=1.6, opacity=0.55))
                anims.append(rows[k - 1][1].animate.set_color(P.SUBTLE))
            self.play(*anims, run_time=1.1)
            self.wait(0.7)

        # The first proposal returns beside the latest for a direct comparison.
        (_, (m0, a0, _)), (_, (m1, a1, _)) = fits[0], fits[-1]
        way = "closer and lighter" if a1 < a0 and m1 < m0 else "elsewhere"
        first = curves[0].copy().set_stroke(P.FG, width=2.6, opacity=1.0)
        cap = layout.say(self, "The first proposal, in white, against the latest, in blue.", cap,
                         hold=False)
        self.play(Create(first), rows[0][1].animate.set_color(P.FG),
                  FadeOut(bar), FadeOut(bar_lab), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0.4)
        self.play(FadeOut(cap), run_time=0.4)
        layout.show_takeaway(
            self, f"From {m0:.1f} M⊕ at {a0:.0f} AU to {m1:.1f} M⊕ at {a1:.0f} AU: "
                  f"the latest proposal sits {way}.", settle=1.0)


class ExclusionStaircase(Scene):
    """The fraction of the predicted orbits ruled out, stepping up with each
    direct search that reported one."""

    def construct(self):
        steps = _track("excluded")
        self.add(layout.scene_title("ACT IV", "The staircase: how much of the prediction is ruled out"))
        y0 = int(steps[0]["t"]) - 1
        y1 = ledger.span()[1]
        plot = Plot((y0, y1), (0, 100), _year_ticks(y0, y1), range(0, 101, 20),
                    "arXiv posting date", "predicted orbits ruled out",
                    height=4.4, centre=(0.35, 0.45), y_fmt="{:g}%")
        viable = plot.band(y0, y1, 0, 100, P.TEAL, opacity=0.08)
        viable_lab = layout.label("still viable", font_size=16, color=P.TEAL)
        viable_lab.move_to(plot.p(y0 + 0.9, 90))
        self.play(FadeIn(plot), FadeIn(viable), FadeIn(viable_lab), run_time=0.8)
        cap = layout.say(self, "Each direct search removes the predicted orbits "
                               "it would have seen.", hold=False)

        before = 0.0
        labels = []
        for k, e in enumerate(steps):
            pay = e["excluded"]
            after = 100.0 * float(pay["cumulative"])
            until = steps[k + 1]["t"] if k + 1 < len(steps) else y1
            block = plot.band(e["t"], y1, before, after, P.RED, opacity=0.30)
            riser = Line(plot.p(e["t"], before), plot.p(e["t"], after), color=P.RED, stroke_width=3)
            tread = Line(plot.p(e["t"], after), plot.p(until, after), color=P.RED, stroke_width=3)
            lab = layout.label(f"{pay['label']}  {after:.0f}%", font_size=17, color=P.RED,
                               weight="BOLD")
            # Label above the tread where it fits, else beside the riser.
            lab.next_to(plot.p(e["t"], after), UP, buff=0.1, aligned_edge=LEFT)
            if lab.width > tread.width:
                lab.next_to(riser, LEFT, buff=0.12)
            self.play(FadeIn(block), Create(riser), Create(tread), FadeIn(lab), run_time=1.0)
            self.wait(0.8)
            labels.append(lab)
            before = after

        cap = layout.say(self, "These are the papers' own running totals, recomputed here.", cap,
                         hold=False)
        self.play(LaggedStart(*[Indicate(lab, scale_factor=1.15, color=P.RED) for lab in labels],
                              lag_ratio=0.5), run_time=2.6)
        timing.hold_to_read(self, cap, settle=0.3)

        # What no search has reached yet, by each paper's own model.
        x_edge = plot.p(y1, 0)[0] + 0.2
        left = Line([x_edge, plot.p(y1, before)[1], 0], [x_edge, plot.p(y1, 100)[1], 0],
                    color=P.TEAL, stroke_width=5)
        left_lab = layout.label(f"{100 - before:.0f}% left", font_size=20, color=P.TEAL,
                                weight="BOLD").next_to(left, RIGHT, buff=0.15)
        cap = layout.say(self, "Each total assumes its paper's model of where the planet "
                               "could be.", cap, hold=False)
        self.play(Create(left), FadeIn(left_lab, shift=LEFT * 0.1), run_time=1.0)
        timing.hold_to_read(self, cap, settle=0.3)
        self.play(FadeOut(cap), run_time=0.4)
        layout.show_takeaway(
            self, f"{len(steps)} searches, no planet: {before:.0f}% of the predicted orbits "
                  f"ruled out, {100 - before:.0f}% left.", settle=1.0)
