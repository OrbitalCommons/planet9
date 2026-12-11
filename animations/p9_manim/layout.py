"""Reusable on-screen furniture: title cards, citation chips, captions, takeaways,
classy equations, and reading-paced end-of-section beats."""
from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    UR,
    DL,
    Create,
    FadeIn,
    FadeOut,
    MathTex,
    Rectangle,
    SurroundingRectangle,
    Text,
    VGroup,
    Write,
)

from . import theme as T
from . import timing


def title_card(title, subtitle=None):
    """Centred title (+ optional subtitle) as a VGroup."""
    parts = [Text(title, color=T.FG, font_size=T.TITLE_SIZE, weight="BOLD")]
    if subtitle:
        sub = Text(subtitle, color=T.MUTED, font_size=T.SMALL_SIZE)
        sub.next_to(parts[0], DOWN, buff=0.35)
        parts.append(sub)
    return VGroup(*parts)


def concept_badge(label):
    """Small pinned 'PREFACE 03' style chip, top-left."""
    chip = Text(label, color=T.TEAL, font_size=20, weight="BOLD")
    chip.to_corner(UP + LEFT, buff=0.4)
    return chip


def citation_chip(text):
    """Author-year / arXiv chip, pinned top-right."""
    t = Text(text, color=T.MUTED, font_size=18)
    t.to_corner(UR, buff=0.4)
    return t


_COUNT_WORDS = ("zero", "one", "two", "three", "four", "five", "six", "seven", "eight",
                "nine", "ten", "eleven", "twelve")


def count_word(n, capital=False):
    """An exported count as prose: "one".."twelve", digits beyond. ``n`` must be
    integer-valued (JSON may hand back 6.0); anything else raises."""
    if isinstance(n, float):
        if not n.is_integer():
            raise ValueError(f"count_word needs a whole number, got {n}")
        n = int(n)
    if not isinstance(n, int):
        raise TypeError(f"count_word needs an int, got {type(n).__name__}")
    if not 1 <= n <= 12:
        return str(n)
    word = _COUNT_WORDS[n]
    return word.capitalize() if capital else word


def label(text, font_size=18, color=None, weight="NORMAL", **kw):
    """A small Text label with even kerning. manim rounds glyph advances to whole
    pixels, so small sizes space unevenly; render at a safe size and scale the
    (vector) result down to the requested visual size."""
    internal = max(font_size, 28)
    t = Text(text, font_size=internal, color=color or T.FG, weight=weight, **kw)
    if internal != font_size:
        t.scale(font_size / internal)
    return t


def centred_lines(text, width, font_size, buff=0.16, **kw):
    """``text`` wrapped to ``width`` characters, each line centred on the block."""
    lines = VGroup(*[label(line, font_size=font_size, **kw)
                     for line in timing.wrap(text, width=width).split("\n")])
    return lines.arrange(DOWN, buff=buff)


def caption(text, font_size=None):
    """Bottom caption line."""
    t = label(text, font_size=font_size or T.SMALL_SIZE, color=T.FG)
    t.to_edge(DOWN, buff=0.45)
    return t


TAKEAWAY_MAX_W = 12.9


def takeaway(text):
    """A highlighted takeaway box near the bottom: one line, or two when one
    would not fit the frame."""
    t = Text(text, color=T.FG, font_size=T.SMALL_SIZE, weight="BOLD")
    if t.width > TAKEAWAY_MAX_W:
        t = centred_lines(text, len(text) // 2 + 8, T.SMALL_SIZE, weight="BOLD")
    if t.width > TAKEAWAY_MAX_W:
        raise ValueError(f"takeaway is {t.width:.1f} wide (limit {TAKEAWAY_MAX_W}): {text!r}")
    box = SurroundingRectangle(t, color=T.TEAL, buff=0.25, corner_radius=0.12)
    box.set_fill(T.TEAL, opacity=0.08)
    g = VGroup(box, t)
    g.to_edge(DOWN, buff=0.5)
    return g


def scene_title(badge, text):
    """The header of a scene that is not a paper: a badge chip pinned top-left
    and a one-line title centred in the header zone."""
    title = label(text, font_size=24, color=T.FG, weight="BOLD")
    title.to_edge(UP, buff=0.32)
    return VGroup(concept_badge(badge), title)


CAPTION_MAX_W = 13.4


def say(scene, text, old=None, hold=True, settle=0.6):
    """Put a caption on screen, replacing ``old`` if given, and by default hold
    it long enough to read. Returns the caption so the caller can replace it.
    A caption is a sentence, so one written without closing punctuation gets its
    full stop here. A caption too long for the frame is an error, not something
    to shrink."""
    if text[-1] not in ".?!:…":
        text += "."
    cap = caption(text)
    if cap.width > CAPTION_MAX_W:
        raise ValueError(f"caption is {cap.width:.1f} wide (limit {CAPTION_MAX_W}): {text!r}")
    if old is not None:
        scene.play(FadeOut(old), run_time=0.3)
    scene.play(FadeIn(cap, shift=UP * 0.1), run_time=0.5)
    if hold:
        timing.hold_to_read(scene, cap, settle=settle)
    return cap


# ---- classy equations -------------------------------------------------------

def equation(tex, color=None, scale=1.0, t2c=None):
    """A LaTeX equation in the house style: serif math, accent colour, optional
    per-symbol colouring via ``t2c`` (a {substring: color} map)."""
    m = MathTex(tex, color=color or T.TEAL, tex_to_color_map=t2c or {})
    return m.scale(scale)


def equation_card(tex, color=None, scale=1.0, t2c=None):
    """A feature equation seated on a faint rounded card — the classy 'hero'
    treatment for a scene's governing relation."""
    m = equation(tex, color=color or T.FG, scale=scale, t2c=t2c)
    card = SurroundingRectangle(m, color=T.MUTED, buff=0.32, corner_radius=0.16)
    card.set_stroke(T.MUTED, width=1.3, opacity=0.6).set_fill("#222436", opacity=0.7)
    return VGroup(card, m)


def show_equation(scene, mobj, settle=1.0, run_time=1.1):
    """Write an equation in and hold it long enough to read (reading-paced)."""
    scene.play(Write(mobj), run_time=run_time)
    timing.hold_to_read(scene, mobj, settle=settle)
    return mobj


def explain_equation(scene, parts, explain, color=None, accent=None, scale=1.0,
                     card=True, where=None):
    """Show an equation, then walk through it TERM BY TERM: highlight each term
    and show a plain-language label for it, in turn, before a final reading hold.

    ``parts`` is a list of LaTeX fragments (e.g. ``[r"v^2", "=", "GM",
    r"\\left(\\frac{2}{r}-\\frac{1}{a}\\right)"]``); each becomes an indexable
    submobject (this avoids the command-splitting pitfalls of substring
    isolation). ``explain`` is a list of ``(part_index, "what it means")``.
    Returns the equation group so the caller can fade it out.
    """
    color = color or T.FG
    accent = accent or T.TEAL
    eq = MathTex(*parts).set_color(color).scale(scale)
    eq.move_to(where if where is not None else UP * 1.7)
    group = eq
    if card:
        rect = SurroundingRectangle(eq, color=T.MUTED, buff=0.3, corner_radius=0.16)
        rect.set_stroke(T.MUTED, width=1.3, opacity=0.6).set_fill("#222436", opacity=0.7)
        group = VGroup(rect, eq)
        scene.play(Create(rect), Write(eq), run_time=1.2)
    else:
        scene.play(Write(eq), run_time=1.1)

    for idx, meaning in explain:
        part = eq[idx] if 0 <= idx < len(eq) else None
        lbl = Text(meaning, color=accent, font_size=T.SMALL_SIZE)
        lbl.to_edge(DOWN, buff=0.7)
        if part is not None:
            box = SurroundingRectangle(part, color=accent, buff=0.06, corner_radius=0.05)
            scene.play(part.animate.set_color(accent), Create(box), FadeIn(lbl), run_time=0.45)
            timing.hold_to_read(scene, meaning, settle=0.4)
            scene.play(part.animate.set_color(color), FadeOut(box), FadeOut(lbl), run_time=0.4)
        else:
            scene.play(FadeIn(lbl), run_time=0.4)
            timing.hold_to_read(scene, meaning, settle=0.4)
            scene.play(FadeOut(lbl), run_time=0.35)
    timing.hold_to_read(scene, eq, settle=1.0)
    return group


# ---- reading-paced end-of-section beat --------------------------------------

def show_takeaway(scene, text, settle=2.5):
    """Fade in the takeaway and HOLD it long enough to read without pausing the
    video (reading time + a still settle pause). Use at the end of every scene."""
    box = takeaway(text)
    scene.play(FadeIn(box, shift=UP * 0.15))
    timing.hold_to_read(scene, text, settle=settle)
    return box
