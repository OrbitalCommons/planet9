"""Reusable text "cards" and the discussion / key-learning presenters.

These render the slower, text-heavy beats: a paper's hypothesis + arguments, its
conclusions, and a prereq scene's key takeaway -- each paced by ``timing`` so the
viewer can read it, followed by a static pause.
"""
import re

from manim import (DOWN, Create, FadeIn, FadeOut, LEFT, Line, RIGHT, Text, UP, VGroup,
                   there_and_back)

from . import theme as T
from . import timing


def _heading(text, color):
    return Text(text, color=color, font_size=30, weight="BOLD")


def bullets(items, color=None, font_size=24, width=58, line_buff=0.28):
    """A left-aligned bulleted list; each item is wrapped to ``width`` chars."""
    color = color or T.FG
    rows = VGroup()
    for it in items:
        wrapped = timing.wrap(it, width=width)
        dot = Text("•", color=color, font_size=font_size)
        body = Text(wrapped, color=color, font_size=font_size, line_spacing=0.8)
        body.next_to(dot, RIGHT, buff=0.18, aligned_edge=UP)
        rows.add(VGroup(dot, body))
    rows.arrange(DOWN, buff=line_buff, aligned_edge=LEFT)
    return rows


def hypothesis_card(hypothesis, arguments, accent=T.BLUE):
    """A 'Hypothesis' heading + claim, then an 'Arguments' bulleted list."""
    head = _heading("Hypothesis", accent).to_edge(UP, buff=0.7)
    claim = Text(timing.wrap(hypothesis, width=56), color=T.FG, font_size=27, line_spacing=0.85)
    claim.next_to(head, DOWN, buff=0.35)
    argh = Text("Arguments presented", color=accent, font_size=22, weight="BOLD")
    argh.next_to(claim, DOWN, buff=0.5).to_edge(LEFT, buff=1.0)
    blist = bullets(arguments, color=T.FG, font_size=23).next_to(argh, DOWN, buff=0.25).to_edge(LEFT, buff=1.0)
    return VGroup(head, claim, argh, blist)


def conclusions_card(points, accent=T.TEAL):
    """A 'Conclusions' heading + bulleted takeaways."""
    head = _heading("Conclusions", accent).to_edge(UP, buff=0.7)
    blist = bullets(points, color=T.FG, font_size=25).next_to(head, DOWN, buff=0.5).to_edge(LEFT, buff=1.0)
    return VGroup(head, blist)


_PLACEHOLDER = re.compile(r"\{([A-Za-z0-9_.\-]+)(?::([^{}]*))?\}")

# The card fills the stage (y from -2.7 to 3.1) and is centred in it.
_STAGE_CENTRE_Y = 0.2
_STAGE_HEIGHT = 5.6
_KEY_MAX_W = 12.0


def _preface_value(path):
    """``anim.json -> preface`` value at a dotted path; integer segments index
    lists. Raises KeyError on a missing segment, naming the whole path."""
    from . import dataio
    v = dataio.section("preface")
    for seg in path.split("."):
        try:
            v = v[int(seg)] if isinstance(v, list) else v[seg]
        except (KeyError, IndexError, ValueError) as err:
            raise KeyError(f"anim.json preface has no {path!r} (failed at {seg!r})") from err
    return v


def _fill(text):
    """Replace every ``{path:spec}`` in ``text`` with the formatted preface value."""
    return _PLACEHOLDER.sub(lambda m: format(_preface_value(m.group(1)), m.group(2) or ""), text)


def _balanced_width(sentence, max_width=48):
    """The narrowest wrap width that keeps ``sentence`` on as few lines as
    ``max_width`` needs, so lines come out even and no word is left alone."""
    n = len(timing.wrap(sentence, width=max_width).split("\n"))
    width = -(-len(sentence) // n)
    while len(timing.wrap(sentence, width=width).split("\n")) > n:
        width += 1
    return width


def key_learning_card(learning, accent=T.TEAL):
    """A preface scene's key learning, centred on the stage: a heading, the one
    number or symbol to remember (large, underlined) with a note saying what it
    is, then the learning as centred lines, one block per sentence. Returns
    ``(head, key, rule, note, lines)`` so the presenter can reveal them in turn."""
    from . import layout
    head = _heading("Key takeaway", accent)
    key = layout.label(_fill(learning["key"]), font_size=76, color=accent, weight="BOLD")
    if key.width > _KEY_MAX_W:
        key.scale_to_fit_width(_KEY_MAX_W)
    note = layout.label(_fill(learning["note"]), font_size=26, color=T.SUBTLE)
    rule = Line(LEFT, RIGHT, color=accent, stroke_width=3)
    rule.set_width(max(key.width, note.width) + 0.8)
    # one block per sentence, so the reveal never stops mid-sentence
    sentences = re.split(r"(?<=[.!?])\s+", _fill(learning["text"]).strip())
    lines = VGroup(*[layout.centred_lines(s, width=_balanced_width(s), font_size=32, buff=0.18,
                                          color=T.FG)
                     for s in sentences]).arrange(DOWN, buff=0.28)
    head.next_to(key, UP, buff=0.4)
    rule.next_to(key, DOWN, buff=0.25)
    note.next_to(rule, DOWN, buff=0.22)
    lines.next_to(note, DOWN, buff=0.7)
    card = VGroup(head, key, rule, note, lines)
    card.move_to([0, _STAGE_CENTRE_Y, 0])
    if card.height > _STAGE_HEIGHT:
        raise ValueError(f"learning card is {card.height:.2f} tall (stage {_STAGE_HEIGHT}): "
                         f"{learning['text']!r}")
    return head, key, rule, note, lines


def _clear(scene):
    if scene.mobjects:
        scene.play(*[FadeOut(m) for m in scene.mobjects], run_time=0.6)


def present_discussion(scene, citation, hypothesis, arguments, conclusions):
    """Hypothesis + arguments beat, then (after the diagram) the conclusions beat."""
    from . import layout
    _clear(scene)
    chip = layout.citation_chip(citation) if citation else None
    hyp = hypothesis_card(hypothesis, arguments)
    if chip:
        scene.add(chip)
    scene.play(FadeIn(hyp, shift=UP * 0.2))
    timing.hold_to_read(scene, hyp)
    scene.play(FadeOut(hyp))

    con = conclusions_card(conclusions)
    scene.play(FadeIn(con, shift=UP * 0.2))
    timing.hold_to_read(scene, con)
    if chip:
        scene.play(FadeOut(con), FadeOut(chip))
    else:
        scene.play(FadeOut(con))


def present_learning(scene, learning):
    """A preface scene's key learning: the heading and key number arrive, the
    note under it, then the learning one sentence at a time, each held for its
    reading time. A last pulse of the key number closes the card."""
    head, key, rule, note, lines = key_learning_card(learning)
    scene.play(FadeIn(head, shift=DOWN * 0.2), FadeIn(key, scale=0.6), Create(rule),
               run_time=0.9)
    scene.play(FadeIn(note, shift=UP * 0.1), run_time=0.4)
    timing.hold_to_read(scene, key, note, settle=0.0)
    for line in lines:
        scene.play(FadeIn(line, shift=UP * 0.1), run_time=0.4)
        scene.wait(max(0.0, timing.reading_time(line, min_seconds=0.6) - 0.4))
    scene.play(key.animate.scale(1.08), rate_func=there_and_back, run_time=0.9)
    scene.wait(0.3)
    scene.play(FadeOut(VGroup(head, key, rule, note, lines)), run_time=0.6)
