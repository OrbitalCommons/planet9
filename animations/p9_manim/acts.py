"""The two beats that frame every act.

* :func:`present_act_card` -- before the act: its title, the question it asks,
  and its papers lit on the publication ribbon.
* :func:`present_act_recap` -- after the act: every paper it covered with how
  its reproduction landed, and where the act leaves the argument.

The act's title, question and closing line are authored in ``manifest.yaml``;
the paper list, dates and reproduction marks come from the ledger.
"""
from collections import Counter

from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    FadeIn,
    FadeOut,
    LaggedStart,
    SurroundingRectangle,
    Transform,
    VGroup,
)

from . import contribution, layout, ledger, timing
from . import theme as T

WITHIN, OUTSIDE, UNCOMPARED = "within", "outside", "uncompared"
MARKS = {
    WITHIN: ("✓", T.GREEN, "match the paper"),
    OUTSIDE: ("Δ", T.ORANGE, "differ from the paper"),
    UNCOMPARED: ("·", T.SUBTLE, "have no like-for-like number"),
}


def status(entry):
    """Use ledger precedence; context-only results are neutral and uncounted."""
    agree = ledger.agreement(entry)
    if agree is None:
        return UNCOMPARED
    return WITHIN if agree[1] else OUTSIDE


def tally(entries):
    """``{status: count}`` over ``entries``, every status present."""
    counts = Counter(status(e) for e in entries)
    return {s: counts.get(s, 0) for s in MARKS}


def date_span(entries):
    first = min(entries, key=lambda e: e["t"])
    last = max(entries, key=lambda e: e["t"])
    return f"{ledger.date_label(first)} to {ledger.date_label(last)}"


def kind_chips(entries, font_size=16):
    """One chip per kind present, most frequent first, each with its count."""
    counts = Counter(e["kind"] for e in entries)
    chips = VGroup()
    for kind, n in counts.most_common():
        text, col = ledger.KINDS[kind]
        chips.add(contribution.chip(f"{n}  {text}", col, font_size=font_size))
    return chips.arrange(RIGHT, buff=0.2)


def present_act_card(scene, act):
    papers = act["papers"]
    crates = {e["crate"] for e in papers}
    rib = contribution.ribbon(lambda e: False)
    lit = contribution.ribbon(lambda e: e["crate"] in crates)

    tag = layout.label(f"ACT {act['act']}", font_size=24, color=T.TEAL, weight="BOLD")
    title = layout.centred_lines(act["title"], 34, 40, weight="BOLD")
    question = layout.centred_lines(act["question"], 54, 28, buff=0.14)
    count = layout.label(f"{len(papers)} papers, {date_span(papers)}", font_size=20,
                         color=T.SUBTLE)
    chips = kind_chips(papers, font_size=18)
    if chips.width > 12.6:
        chips.scale_to_fit_width(12.6)
    count.move_to([0, -2.4, 0])
    chips.move_to([0, -3.15, 0])
    # Tag, title and question are centred together in the space above the
    # count rather than hung under the ribbon.
    block = VGroup(tag, title, question)
    tag.next_to(title, UP, buff=0.35)
    question.next_to(title, DOWN, buff=0.6)
    block.move_to([0, (2.6 + count.get_top()[1]) / 2, 0])

    scene.play(FadeIn(rib), FadeIn(tag), run_time=0.7)
    scene.play(FadeIn(title, shift=UP * 0.15), run_time=0.8)
    scene.play(Transform(rib[2], lit[2]), FadeIn(count), run_time=1.2)
    scene.play(FadeIn(chips, shift=UP * 0.1), run_time=0.6)
    scene.play(FadeIn(question, shift=UP * 0.1), run_time=0.7)
    timing.hold_to_read(scene, title, question, settle=1.6)
    scene.play(FadeOut(VGroup(rib, tag, title, question, count, chips)), run_time=0.6)


ROW_H = 0.66
ROWS_PER_COLUMN = 6
PAPERS_PER_PAGE = 2 * ROWS_PER_COLUMN


def _paper_row(entry):
    glyph, col, _ = MARKS[status(entry)]
    mark = layout.label(glyph, font_size=18, color=col, weight="BOLD")
    year = layout.label(str(entry["date"])[:4], font_size=16, color=T.SUBTLE)
    _, kind_col = ledger.kind_label(entry)
    head = layout.label(timing.wrap(entry["headline"], width=32),
                        font_size=16, color=kind_col, line_spacing=0.85)
    year.move_to([0.6, 0, 0])
    head.move_to([1.05, 0, 0], aligned_edge=LEFT)
    return VGroup(mark, year, head)


def paper_table(entries):
    """The act's papers in playing order, in columns of ROWS_PER_COLUMN: mark,
    year, headline (coloured by kind)."""
    columns = VGroup()
    for start in range(0, len(entries), ROWS_PER_COLUMN):
        col = VGroup()
        for k, e in enumerate(entries[start:start + ROWS_PER_COLUMN]):
            col.add(_paper_row(e).shift(DOWN * ROW_H * k))
        columns.add(col)
    for k, col in enumerate(columns[1:], start=1):
        col.next_to(columns[k - 1], RIGHT, buff=0.7, aligned_edge=UP)
    return columns


def mark_legend(entries):
    counts = tally(entries)
    items = VGroup()
    for s, (glyph, col, meaning) in MARKS.items():
        if counts[s] == 0:
            continue
        mark = layout.label(glyph, font_size=20, color=col, weight="BOLD")
        text = layout.label(f"{counts[s]} {meaning}", font_size=18, color=T.FG)
        items.add(VGroup(mark, text).arrange(RIGHT, buff=0.12))
    return items.arrange(RIGHT, buff=0.55)


def leaves_box(text):
    body = layout.label(timing.wrap(text, width=80), font_size=20, weight="BOLD",
                        line_spacing=0.9)
    box = SurroundingRectangle(body, color=T.TEAL, buff=0.22, corner_radius=0.12)
    box.set_fill(T.TEAL, opacity=0.08)
    return VGroup(box, body)


def present_act_recap(scene, act):
    papers = act["papers"]
    head = layout.label(f"ACT {act['act']}", font_size=22, color=T.TEAL, weight="BOLD")
    head.to_edge(UP, buff=0.3).to_edge(LEFT, buff=0.5)
    title = layout.label(act["title"], font_size=22, weight="BOLD")
    title.next_to(head, RIGHT, buff=0.3)
    legend = mark_legend(papers)
    leaves = leaves_box(act["leaves"])
    leaves.to_edge(DOWN, buff=0.35)
    legend.next_to(leaves, UP, buff=0.3)
    # Paginate instead of shrinking longer acts below the 16-point floor.
    top, bottom = 3.05, legend.get_top()[1] + 0.35
    pages = [papers[start:start + PAPERS_PER_PAGE]
             for start in range(0, len(papers), PAPERS_PER_PAGE)]
    scene.play(FadeIn(head), FadeIn(title), run_time=0.6)
    scene.play(FadeIn(legend), run_time=0.6)
    timing.hold_to_read(scene, legend, settle=0.8)
    for index, entries in enumerate(pages):
        table = paper_table(entries)
        scale = min(13.0 / table.width, (top - bottom) / table.height, 1.5)
        if scale < 1:
            raise ValueError("Act recap page exceeds the stage at 16 points")
        table.scale(scale).move_to([0, (top + bottom) / 2, 0])
        page = layout.label(f"{index + 1} / {len(pages)}", font_size=16,
                            color=T.SUBTLE).to_corner(UP + RIGHT, buff=0.35)
        rows = [row for col in table for row in col]
        scene.play(FadeIn(page), LaggedStart(
            *[FadeIn(row, shift=RIGHT * 0.1) for row in rows], lag_ratio=0.08),
            run_time=min(4.0, 0.8 + 0.15 * len(rows)))
        timing.hold_to_read(scene, *[e["headline"] for e in entries], settle=1.0)
        if index + 1 < len(pages):
            scene.play(FadeOut(table), FadeOut(page), run_time=0.5)
    scene.play(FadeIn(leaves, shift=UP * 0.12), run_time=0.7)
    timing.hold_to_read(scene, act["leaves"], settle=2.0)
    scene.play(FadeOut(VGroup(head, title, table, page, legend, leaves)), run_time=0.6)
