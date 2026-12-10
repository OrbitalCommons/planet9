"""The closing roll.

Scene: Credits. Every paper the film covered, in posting order, a few pages at
a time with a kind-coloured mark beside each citation; then who proposed the
planet, and where the code lives. The list and the counts come from the ledger.
"""
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    FadeIn,
    FadeOut,
    LaggedStart,
    Scene,
    Square,
    VGroup,
)

import p9_manim as P
from p9_manim import acts, layout, ledger, timing

FONT = 19
COLUMNS = 2
COLUMN_W = 6.4
# Each page holds COLUMNS columns of ROWS line slots; a wrapped citation takes two.
ROWS = 13
PITCH = 0.42
WRAP_PITCH = 0.3
TOP = 2.55
REPOSITORY = "github.com/OrbitalCommons/planet9"


def _cite(e):
    """A citation line with its kind mark; a citation too wide for its column
    breaks at the author separator nearest its middle."""
    _, col = ledger.kind_label(e)
    text = e["cite"]
    line = layout.label(text, font_size=FONT)
    if line.width > COLUMN_W - 0.5:
        cuts = [k for k in range(len(text)) if text.startswith((", ", " & "), k)]
        cut = min(cuts, key=lambda k: abs(k - len(text) / 2))
        head = text[:cut + 1].rstrip() if text[cut] == "," else text[:cut]
        line = VGroup(layout.label(head, font_size=FONT),
                      layout.label(text[cut + 1:].strip(), font_size=FONT))
        line.arrange(DOWN, buff=WRAP_PITCH - line[0].height, aligned_edge=LEFT)
    mark = Square(side_length=0.15, stroke_width=0).set_fill(col, opacity=0.95)
    mark.next_to(line[0] if isinstance(line, VGroup) else line, LEFT, buff=0.18)
    return VGroup(mark, line), 2 if isinstance(line, VGroup) else 1


def _pages(papers):
    """Pack the citations in order into pages of COLUMNS x ROWS slots."""
    pages, page, col, used = [], VGroup(), 0, 0
    entries = []
    for e in papers:
        item, slots = _cite(e)
        if used + slots > ROWS:
            col, used = col + 1, 0
            if col == COLUMNS:
                pages.append((page, entries))
                page, entries, col = VGroup(), [], 0
        x = -COLUMN_W * COLUMNS / 2 + 0.3 + COLUMN_W * col
        item.move_to([x, TOP - PITCH * used, 0], aligned_edge=UP + LEFT)
        page.add(item)
        entries.append(e)
        used += slots
    if len(page):
        pages.append((page, entries))
    return pages


class Credits(Scene):
    """The papers, then the people and the repository."""

    def construct(self):
        papers = ledger.entries()
        header = layout.scene_title("CREDITS", f"The {len(papers)} papers, in posting order")
        self.add(header)
        span = None
        for page, entries in _pages(papers):
            new_span = layout.label(acts.date_span(entries), font_size=20, color=P.TEAL,
                                    weight="BOLD").move_to([0, 2.95, 0])
            self.play(FadeIn(new_span) if span is None else FadeIn(new_span, shift=LEFT * 0.2),
                      *([] if span is None else [FadeOut(span, shift=LEFT * 0.2)]),
                      LaggedStart(*[FadeIn(item, shift=UP * 0.05) for item in page],
                                  lag_ratio=0.06), run_time=2.4)
            self.wait(4.0)
            self.play(FadeOut(page), run_time=0.5)
            span = new_span
        self.play(FadeOut(span), FadeOut(header), run_time=0.4)

        title = layout.label("The Whole Sky", font_size=48, weight="BOLD")
        lines = VGroup(
            layout.label(f"{len(papers)} papers, {acts.date_span(papers)}, "
                         "each recomputed in its own Rust crate", font_size=24),
            layout.label("Planet Nine was proposed by Konstantin Batygin and "
                         "Michael E. Brown, Caltech.", font_size=24),
            layout.label("The papers belong to their authors. "
                         "Any error in a reproduction is ours.", font_size=24),
            layout.label(REPOSITORY, font_size=26, color=P.TEAL, weight="BOLD"),
            layout.label("Animated with Manim Community", font_size=19, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.38)
        card = VGroup(title, lines).arrange(DOWN, buff=0.6).move_to([0, 0.2, 0])
        self.play(FadeIn(title, shift=UP * 0.15), run_time=0.9)
        self.play(LaggedStart(*[FadeIn(line, shift=UP * 0.08) for line in lines], lag_ratio=0.5),
                  run_time=3.0)
        # The lines arrive one by one, so only the two longest still need a hold.
        timing.hold_to_read(self, lines[1], lines[2], settle=1.0)
        self.play(FadeOut(card), run_time=1.2)
