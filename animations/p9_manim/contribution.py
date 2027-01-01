"""The two beats that frame every paper scene.

* :func:`present_claim` -- before the scene: where we are in time, who is
  speaking, and what they set out to show.
* :func:`present_contribution` -- after the scene: what the field knew the day
  after that it did not know the day before, shown on the gauge the paper
  moves, with the workspace's reproduced number set against the published one.
"""
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Dot,
    FadeIn,
    FadeOut,
    Line,
    RoundedRectangle,
    SurroundingRectangle,
    VGroup,
)

from . import gauges, layout, ledger, timing
from . import theme as T

RIBBON_W = 12.4
RIBBON_Y = 3.2
# Top edge of the text and gauge on the "what this paper added" beat.
ADDS_TOP = 1.65
# The free stage under the citation row; these beats carry no caption, so it
# runs down to the frame margin.
STAGE_TOP, STAGE_BOTTOM = 1.75, -3.65
# Least clearance between the result readout and the text or gauge above it.
READOUT_MIN_GAP = 0.1


def timeline(entry):
    """The publication ribbon as one paper sees it: past ticks bright, future
    ticks dim, this paper marked and dated."""
    return ribbon(lambda e: e["t"] <= entry["t"], marked=entry)


def ribbon(lit, marked=None):
    """The publication ribbon: every ledger paper as a tick coloured by kind,
    bright where ``lit(entry)`` holds and dim elsewhere, with the ``marked``
    paper (if any) shown as a dated dot. ``ribbon(...)[2]`` holds the ticks in
    ledger order."""
    y0, y1 = ledger.span()
    x0 = -RIBBON_W / 2

    def x_of(t):
        return x0 + RIBBON_W * (t - y0) / (y1 - y0)

    base = Line([x0, RIBBON_Y, 0], [x0 + RIBBON_W, RIBBON_Y, 0], color=T.MUTED, stroke_width=1.5)
    years = VGroup()
    for y in range(y0, y1 + 1, 2):
        years.add(Line([x_of(y), RIBBON_Y - 0.07, 0], [x_of(y), RIBBON_Y + 0.07, 0],
                       color=T.MUTED, stroke_width=1.2))
        years.add(layout.label(str(y), font_size=16, color=T.SUBTLE)
                  .move_to([x_of(y), RIBBON_Y - 0.3, 0]))
    ticks = VGroup()
    marker = None
    stack = {}
    for e in ledger.entries():
        slot = round(e["t"] * 6)
        level = stack.get(slot, 0)
        stack[slot] = level + 1
        _, col = ledger.kind_label(e)
        x = x_of(e["t"])
        yb = RIBBON_Y + 0.08 + 0.13 * level
        tick = Line([x, yb, 0], [x, yb + 0.1, 0], color=col, stroke_width=2.2)
        if marked is not None and e["crate"] == marked["crate"]:
            marker = (x, col)
            tick.set_stroke(width=0)
        elif lit(e):
            tick.set_stroke(opacity=0.9)
        else:
            tick.set_stroke(opacity=0.22)
        ticks.add(tick)
    g = VGroup(base, years, ticks)
    if marker:
        x, col = marker
        dot = Dot([x, RIBBON_Y, 0], radius=0.09, color=col).set_z_index(3)
        when = layout.label(ledger.date_label(marked), font_size=16, color=col, weight="BOLD")
        when.move_to([min(max(x, x0 + 0.5), x0 + RIBBON_W - 0.5), RIBBON_Y - 0.62, 0])
        g.add(dot, when)
    return g


def kind_chip(entry):
    return chip(*ledger.kind_label(entry))


def chip(text, col, font_size=16):
    """A small outlined tag, as used for a paper's kind."""
    lab = layout.label(text, font_size=font_size, color=col, weight="BOLD")
    box = RoundedRectangle(width=lab.width + 0.3, height=lab.height + 0.2,
                           corner_radius=0.08, color=col, stroke_width=1.3)
    box.set_fill(col, opacity=0.10)
    lab.move_to(box)
    return VGroup(box, lab)


def header(entry):
    """Kind chip + citation line, left-aligned under the ribbon."""
    chip = kind_chip(entry)
    cite = layout.label(f"{entry['cite']}   arXiv:{entry['arxiv']}", font_size=18, color=T.SUBTLE)
    row = VGroup(chip, cite).arrange(RIGHT, buff=0.25)
    row.move_to([0, 2.1, 0]).to_edge(LEFT, buff=0.9)
    return row


def _body(text, width, font_size, color=None, weight="NORMAL"):
    return layout.label(timing.wrap(text, width=width), font_size=font_size,
                        color=color or T.FG, weight=weight, line_spacing=0.9)


RESULT_MAX_W = 12.4


def _miss(r, ratio):
    """How far a point result is from the paper's, in the units a viewer reads:
    percentage points for a percentage, sigma for a significance, else percent."""
    fmt = r.get("fmt")
    if r.get("reproduced") is not None and r.get("published") is not None:
        d = float(r["reproduced"]) - float(r["published"])
        side = "high" if d > 0 else "low"
        if fmt in ledger.PCT_FORMATS:
            return f"{100 * abs(d):.{max(1, int(fmt[-1]))}f} points {side}"
        if fmt == "sigma":
            return f"{abs(d):.1f}σ {side}"
    if ratio is None:
        return "outside tolerance"
    percent = 100 * abs(ratio - 1)
    amount = f"{percent:.2g}" if percent < 0.5 else f"{percent:.0f}"
    return f"{amount}% {'high' if ratio > 1 else 'low'}"


def result_row(entry):
    """Show point differences, bound verdicts, or a neutral context-only note.

    The label sits over one row of reproduced / published / verdict. A result
    the paper gives no number for says so, unless the label already quotes the
    paper's range."""
    r = entry.get("result")
    if not r:
        return None
    fmt = r.get("fmt")
    rep = ledger.format_value(r.get("reproduced"), fmt)
    pub = ledger.format_value(r.get("published"), fmt) if r.get("published") is not None else None
    if rep is None and pub is None:
        return None
    agree = ledger.agreement(entry)
    comparison = r.get("comparison")
    color = T.FG if agree is None else (T.GREEN if agree[1] else T.ORANGE)
    heading = layout.label(str(r["label"]), font_size=19, color=T.SUBTLE)
    parts = []
    if rep is not None:
        parts.append(layout.label(ledger.value_heading(entry), font_size=18, color=T.SUBTLE))
        parts.append(layout.label(rep, font_size=24, color=color, weight="BOLD"))
    if pub is not None:
        parts.append(layout.label("paper", font_size=18, color=T.SUBTLE))
        parts.append(layout.label(pub, font_size=24, color=T.FG, weight="BOLD"))
    elif "paper:" not in str(r["label"]):
        parts.append(layout.label("paper: no number to compare", font_size=18, color=T.SUBTLE))
    if agree is not None:
        ratio, within = agree
        if comparison and comparison["kind"] == "interval":
            # Our small-count interval, tested for the paper's value.
            wording = f"paper's value {'inside' if within else 'outside'} our interval"
            parts.append(layout.label(wording, font_size=19, color=color))
        elif comparison:
            bound = "range" if comparison["kind"] == "range" else "limit"
            wording = f"{'within' if within else 'outside'} the paper's {bound}"
            parts.append(layout.label(wording, font_size=19, color=color))
        elif within:
            parts.append(layout.label("✓", font_size=24, color=T.GREEN, weight="BOLD"))
        else:
            parts.append(layout.label(_miss(r, ratio), font_size=19, color=T.ORANGE,
                                      weight="BOLD"))
    row = VGroup(*parts).arrange(RIGHT, buff=0.24)
    for m in (row, heading):
        if m.width > RESULT_MAX_W:
            m.scale_to_fit_width(RESULT_MAX_W)
    row = VGroup(heading, row).arrange(DOWN, buff=0.12)
    if comparison and comparison.get("note"):
        note = layout.label(timing.wrap(comparison["note"], width=80),
                            font_size=18, color=T.SUBTLE)
        row = VGroup(row, note).arrange(DOWN, buff=0.14)
    box = SurroundingRectangle(row, color=T.MUTED, buff=0.18, corner_radius=0.1)
    box.set_stroke(opacity=0.7).set_fill("#1f2030", opacity=0.85)
    return VGroup(box, row)


def present_claim(scene, entry):
    """Before the scene: the date on the ribbon, the citation, the headline and
    the claim under test."""
    rib = timeline(entry)
    head = header(entry)
    title = layout.centred_lines(entry["headline"], 46, 42, weight="BOLD")
    claim = _body(entry["claim"], 56, 30, color=T.FG)
    # Centred in the stage under the citation row, not hung from its top.
    VGroup(title, claim).arrange(DOWN, buff=0.7).move_to([0, (STAGE_TOP + STAGE_BOTTOM) / 2, 0])
    scene.play(FadeIn(rib), run_time=0.8)
    scene.play(FadeIn(head, shift=RIGHT * 0.15), FadeIn(title, shift=UP * 0.15), run_time=0.8)
    scene.play(FadeIn(claim, shift=UP * 0.1), run_time=0.6)
    timing.hold_to_read(scene, title, claim, settle=1.2)
    scene.play(FadeOut(VGroup(rib, head, title, claim)), run_time=0.6)


def present_contribution(scene, entry):
    """After the scene: what the paper added, on the gauge it moves."""
    rib = timeline(entry)
    head = header(entry)
    adds_h = layout.label("What this paper added", font_size=20, color=T.TEAL, weight="BOLD")
    panel, animate = gauges.build(entry)
    res = result_row(entry)
    # Without a gauge the text has the stage to itself, so it is set larger:
    # as large as fits over the readout.
    if panel is not None:
        adds = _body(entry["adds"], 34, 23)
    else:
        room = STAGE_TOP - STAGE_BOTTOM - (res.height + 0.55 if res is not None else 0.0)
        for width, size in ((52, 29), (58, 26), (64, 24)):
            adds = _body(entry["adds"], width, size)
            if adds.height + adds_h.height + 0.3 <= room:
                break
    col = VGroup(adds_h, adds).arrange(DOWN, buff=0.3, aligned_edge=LEFT)
    if panel is not None:
        panel.scale(1.25)
        # Both hang from one line under the header, so a long text grows
        # downward instead of into the citation.
        col.to_edge(LEFT, buff=0.7)
        col.shift(UP * (ADDS_TOP - col.get_top()[1]))
        panel.move_to([3.0, 0, 0])
        panel.shift(UP * (ADDS_TOP - panel.get_top()[1]))
        if res is not None:
            # A readout with a note is three rows tall. Where it would not fit
            # under the gauge, the gauge gives up some of its enlargement.
            room = ADDS_TOP - (STAGE_BOTTOM + res.height + READOUT_MIN_GAP)
            if panel.height > room:
                panel.scale(max(room / panel.height, 1 / 1.25), about_edge=UP)
            low = min(col.get_bottom()[1], panel.get_bottom()[1])
            res.move_to([0, low - 0.3 - res.height / 2, 0])
            # Never into the frame margin: lift it.
            lift = STAGE_BOTTOM - res.get_bottom()[1]
            if lift > 0:
                res.shift(UP * lift)
            # If the lift carried it up beside the last lines of a long text,
            # it sits under the gauge instead, where there is width for that
            # (the frame is 14.2 wide).
            beside_text = res.get_top()[1] > col.get_bottom()[1] - READOUT_MIN_GAP
            left, right = panel.get_x() - res.width / 2, panel.get_x() + res.width / 2
            if beside_text and left >= col.get_right()[0] + 0.2 and right <= 6.8:
                res.set_x(panel.get_x())
    else:
        # The readout sits under the text, and the two are centred together in
        # the stage, so no band is left empty between them.
        block = VGroup(col, res) if res is not None else VGroup(col)
        block.arrange(DOWN, buff=0.55).move_to([0, (STAGE_TOP + STAGE_BOTTOM) / 2, 0])
        col.set_x(0)

    scene.play(FadeIn(rib), FadeIn(head), run_time=0.7)
    scene.play(FadeIn(col, shift=UP * 0.12), run_time=0.7)
    if panel is not None:
        scene.play(FadeIn(panel), run_time=0.6)
        scene.wait(0.6)
        animate(scene)
    timing.hold_to_read(scene, adds, settle=0.8)
    if res is not None:
        scene.play(FadeIn(res, shift=UP * 0.1), run_time=0.6)
        timing.hold_to_read(scene, res, settle=1.4)
    scene.play(*[FadeOut(m) for m in scene.mobjects], run_time=0.6)
