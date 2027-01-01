"""The reproduction scorecard, played after the five acts.

Scene: Scorecard. Every paper is a square; comparable positive point ratios
move onto one axis, reproduced / published. Bounds retain their verdict in
the tally but do not imply a point prediction on that axis.

Every value is ``ledger.agreement`` of a ledger entry: the same comparison each
paper's Adds beat already showed.
"""
from collections import Counter

import numpy as np
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Dot,
    FadeIn,
    FadeOut,
    GrowFromEdge,
    LaggedStart,
    Line,
    Rectangle,
    ReplacementTransform,
    Scene,
    Square,
    VGroup,
)

import p9_manim as P
from p9_manim import acts, layout, ledger, timing

PER_ROW = 19
SIDE, GAP = 0.42, 0.14

# The ratio axis: log scale, wide enough for the worst miss in the ledger.
AXIS_TICKS = (0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0)
AXIS_LEFT, AXIS_W, AXIS_Y = -6.0, 12.0, -1.1
BIN = 0.035     # dex per column of stacked dots
DOT_R = 0.062
LABELLED_MISSES = 4
# Height of the first miss label above the axis, and the step to the next.
NOTE_Y, NOTE_STEP = 1.5, 0.42
# The tally blocks: centres, top of the counts, squares per row.
TALLY_X = (-4.4, 0.0, 4.4)
TALLY_TOP = 3.0
TALLY_PER_ROW = 7
# A display band, not a tolerance: how many point comparisons land this close.
NEAR = 0.20


def _x(ratio):
    lo, hi = np.log10(AXIS_TICKS[0]), np.log10(AXIS_TICKS[-1])
    return AXIS_LEFT + AXIS_W * (np.log10(ratio) - lo) / (hi - lo)


def _ratio_axis():
    line = Line([AXIS_LEFT, AXIS_Y, 0], [AXIS_LEFT + AXIS_W, AXIS_Y, 0], color=P.MUTED,
                stroke_width=2)
    marks = VGroup()
    for r in AXIS_TICKS:
        at = np.array([_x(r), AXIS_Y, 0])
        marks.add(Line(at, at + DOWN * 0.1, color=P.MUTED, stroke_width=1.5))
        marks.add(layout.label(f"×{r:g}", font_size=17, color=P.SUBTLE).next_to(at, DOWN, buff=0.14))
    title = layout.label("our number ÷ the paper's number", font_size=18)
    title.move_to([0, AXIS_Y - 0.7, 0])
    return VGroup(line, marks, title)


class Scorecard(Scene):
    """All the reproductions at once: which landed, which missed, and by how much."""

    def construct(self):
        papers = ledger.entries()
        counts = acts.tally(papers)
        compared = counts[acts.WITHIN] + counts[acts.OUTSIDE]
        ratio_papers = [e for e in papers if ledger.agreement(e) is not None
                        and ledger.agreement(e)[0] is not None
                        and ledger.agreement(e)[0] > 0]
        ratio_crates = {e["crate"] for e in ratio_papers}
        self.add(layout.scene_title("SCORECARD", "How well did the reproductions land?"))

        squares = VGroup()
        for k, e in enumerate(papers):
            _, col = ledger.kind_label(e)
            sq = Square(side_length=SIDE, stroke_width=0).set_fill(col, opacity=0.85)
            sq.move_to([(k % PER_ROW) * (SIDE + GAP), -(k // PER_ROW) * (SIDE + GAP), 0])
            squares.add(sq)
        squares.move_to([0, 1.3, 0])
        cap = layout.say(self, f"{len(papers)} papers in posting order, "
                               "coloured by kind as on the ribbon.", hold=False)
        self.play(LaggedStart(*[FadeIn(s, scale=0.6) for s in squares], lag_ratio=0.02),
                  run_time=2.2)
        timing.hold_to_read(self, cap, settle=0.0)

        self.play(*[sq.animate.set_fill(acts.MARKS[acts.status(e)][1], opacity=0.9)
                    for sq, e in zip(squares, papers)], run_time=1.0)
        cap = layout.say(self, "Now coloured by how our recomputation compares "
                               "with the published number.", cap)

        # The tally: the squares sort into three blocks under their counts.
        heads, slots = VGroup(), {}
        for k, (s, (glyph, col, meaning)) in enumerate(acts.MARKS.items()):
            x = TALLY_X[k]
            n = layout.label(str(counts[s]), font_size=60, color=col, weight="BOLD")
            what = layout.label(f"{glyph} {meaning}", font_size=20, color=P.FG)
            n.move_to([x, TALLY_TOP - n.height / 2, 0])
            what.next_to(n, DOWN, buff=0.12)
            heads.add(VGroup(n, what))
            slots[s] = (x, what.get_bottom()[1] - 0.3)
        sorted_to, used = [], {s: 0 for s in acts.MARKS}
        for sq, e in zip(squares, papers):
            s = acts.status(e)
            x, top = slots[s]
            k = used[s]
            used[s] += 1
            sorted_to.append(np.array([x + (k % TALLY_PER_ROW - (TALLY_PER_ROW - 1) / 2)
                                       * (SIDE + GAP),
                                       top - SIDE / 2 - (k // TALLY_PER_ROW) * (SIDE + GAP), 0]))
        self.play(*[sq.animate.move_to(at) for sq, at in zip(squares, sorted_to)],
                  LaggedStart(*[FadeIn(h, shift=DOWN * 0.1) for h in heads], lag_ratio=0.3),
                  run_time=1.6)
        cap = layout.say(self, f"{counts[acts.WITHIN]} match the paper, "
                               f"{counts[acts.OUTSIDE]} differ, and {counts[acts.UNCOMPARED]} "
                               "have no like-for-like number.", cap)

        # The same tally, kept small in the corner while the axis takes the stage.
        corner = VGroup()
        for s, (glyph, col, meaning) in acts.MARKS.items():
            corner.add(VGroup(layout.label(glyph, font_size=20, color=col, weight="BOLD"),
                              layout.label(f"{counts[s]} {meaning}", font_size=19, color=P.FG))
                       .arrange(RIGHT, buff=0.12))
        corner.arrange(DOWN, buff=0.14, aligned_edge=LEFT)
        corner.move_to([-6.6, 2.95, 0], aligned_edge=UP + LEFT)

        # Only point ratios fall onto the axis, stacked in narrow columns.
        axis = _ratio_axis()
        band = Rectangle(width=_x(1 + ledger.DEFAULT_TOLERANCE) - _x(1 - ledger.DEFAULT_TOLERANCE),
                         height=4.1, stroke_width=0).set_fill(P.GREEN, opacity=0.13)
        band.move_to([_x(1.0), AXIS_Y, 0], aligned_edge=DOWN)
        band_lab = layout.label(f"±{100 * ledger.DEFAULT_TOLERANCE:.0f}% guide", font_size=17,
                                color=P.GREEN)
        band_lab.next_to(band.get_corner(UP + RIGHT), RIGHT, buff=0.15, aligned_edge=UP)
        columns = Counter(round(np.log10(ledger.agreement(e)[0]) / BIN)
                          for e in ratio_papers)
        tallest = max(columns.values(), default=1)
        # Fit even a crowded agreement column below the header. Text and
        # ratio positions keep their sizes; only the plotted dots adapt.
        dot_radius = min(DOT_R, (2.9 - AXIS_Y - 0.14) / (2.2 * (tallest - 1) + 1))
        gone, moves, dots, heights = [], [], {}, {}
        for sq, e in zip(squares, papers):
            agree = ledger.agreement(e)
            if e["crate"] not in ratio_crates:
                gone.append(FadeOut(sq))
                continue
            column = round(np.log10(agree[0]) / BIN)
            level = heights.get(column, 0)
            heights[column] = level + 1
            dot = Dot([_x(10 ** (column * BIN)), AXIS_Y + 0.14 + 2.2 * dot_radius * level, 0],
                      radius=dot_radius, color=acts.MARKS[acts.status(e)][1])
            dots[e["crate"]] = dot
            moves.append(ReplacementTransform(sq, dot))
        self.play(*gone, FadeOut(heads), run_time=0.6)
        # The axis comes first and the guide band after the dots land, so the
        # band never sits on the squares in flight.
        self.play(FadeIn(axis), FadeIn(corner, shift=LEFT * 0.1), run_time=0.6)
        cap = layout.say(self, f"{len(ratio_papers)} point comparisons fall on one axis: "
                               "ours divided by theirs.", cap, hold=False)
        self.play(LaggedStart(*moves, lag_ratio=0.03), run_time=2.6)
        self.play(FadeIn(band), FadeIn(band_lab), run_time=0.6)
        timing.hold_to_read(self, cap, settle=0.3)
        # A point comparison whose sign disagrees with the paper has a ratio but
        # no place on a logarithmic axis. It is a miss, not a limit.
        wrong_sign = sum(1 for e in papers if ledger.agreement(e) is not None
                         and ledger.agreement(e)[0] is not None
                         and ledger.agreement(e)[0] <= 0)
        if wrong_sign:
            which = ("One more comparison has" if wrong_sign == 1
                     else f"{wrong_sign} more comparisons have")
            cap = layout.say(self, f"{which} the opposite sign to the paper, "
                                   "so no place on this axis.", cap)
        bounds = compared - len(ratio_papers) - wrong_sign
        if bounds:
            # Exported comparisons: upper limits, published ranges and our own
            # binomial intervals. None has a single ratio to plot.
            which = ("One more result is judged against a limit, range or interval"
                     if bounds == 1
                     else f"{bounds} more results are judged against limits, ranges or intervals")
            cap = layout.say(self, f"{which} and kept off this axis.", cap)

        misses = sorted((e for e in ratio_papers if acts.status(e) == acts.OUTSIDE),
                        key=lambda e: -abs(np.log10(ledger.agreement(e)[0])))
        # Each label sits on its own level above its dot, on the side away from
        # the crowd at ×1, with a leader down to the dot.
        notes = VGroup()
        for k, e in enumerate(sorted(misses[:LABELLED_MISSES],
                                     key=lambda e: ledger.agreement(e)[0])):
            ratio = ledger.agreement(e)[0]
            at = dots[e["crate"]].get_center()
            text = layout.label(f"{e['cite']}  ×{ratio:.2g}", font_size=17, color=P.ORANGE)
            top = np.array([at[0], AXIS_Y + NOTE_Y + NOTE_STEP * k, 0])
            text.next_to(top, UP, buff=0.06, aligned_edge=RIGHT if ratio < 1 else LEFT)
            text.shift(RIGHT * max(0.0, -6.8 - text.get_left()[0])
                       + LEFT * max(0.0, text.get_right()[0] - 6.8))
            leader = Line(at + UP * 0.1, top, color=P.ORANGE, stroke_width=1.4)
            notes.add(VGroup(leader.set_stroke(opacity=0.6), text))
        self.play(LaggedStart(*[FadeIn(n, shift=UP * 0.08) for n in notes], lag_ratio=0.3),
                  run_time=1.4)
        cap = layout.say(self, "The furthest misses are named. "
                               "Each was shown at its paper, with its size.", cap)

        near = sum(1 for e in ratio_papers if abs(ledger.agreement(e)[0] - 1.0) <= NEAR)
        wide = Rectangle(width=_x(1 + NEAR) - _x(1 - NEAR), height=3.0, color=P.TEAL,
                         stroke_width=1.6).set_fill(P.TEAL, opacity=0.05)
        wide.move_to([_x(1.0), AXIS_Y, 0], aligned_edge=DOWN)
        cap = layout.say(self, f"{near} of these {len(ratio_papers)} point comparisons "
                               f"land within {100 * NEAR:.0f}% of the paper.", cap, hold=False)
        self.play(GrowFromEdge(wide, DOWN), run_time=1.0)
        timing.hold_to_read(self, cap, settle=0.3)
        self.play(FadeOut(cap), run_time=0.4)
        layout.show_takeaway(
            self, f"{counts[acts.WITHIN]} of {compared} comparable results meet their "
                  f"tolerance or bound; {counts[acts.OUTSIDE]} differ.", settle=1.0)
