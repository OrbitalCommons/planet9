"""Small drawing helpers for hand-drawn figures: polylines, label panels, a
linear plotting frame, hand-ticked axes with 16 pt+ labels, and label
spreading. The preface uses all of them; several paper scenes use
``plot_axes`` for its readable tick labels.
"""
import numpy as np
from manim import DOWN, LEFT, PI, UP, FadeOut, Line, VGroup, VMobject

from . import layout, widgets
from . import theme as T


def u(angle):
    """Unit vector at ``angle`` radians in the scene plane."""
    return np.array([np.cos(angle), np.sin(angle), 0.0])


def poly(points, color, width=2.0, opacity=1.0):
    """An open polyline through ``points``."""
    m = VMobject(stroke_color=color, stroke_width=width, stroke_opacity=opacity)
    m.set_points_as_corners(points)
    return m


def panel(lines, anchor, font_size=20, buff=0.2):
    """A left-aligned stack of (text, colour) rows with its top-left at ``anchor``."""
    g = VGroup(*[layout.label(t, font_size=font_size, color=c) for t, c in lines])
    g.arrange(DOWN, buff=buff, aligned_edge=LEFT)
    g.move_to(anchor, aligned_edge=UP + LEFT)
    return g


def unsay(scene, *caps):
    """Fade captions (or anything else) out together."""
    scene.play(*[FadeOut(c) for c in caps], run_time=0.4)


def spread(ys, gap):
    """Push label heights apart so sorted neighbours sit at least ``gap`` apart."""
    order = np.argsort(ys)
    out = np.array(ys, dtype=float)
    for k in range(1, len(order)):
        a, b = order[k - 1], order[k]
        if out[b] - out[a] < gap:
            out[b] = out[a] + gap
    return out


def plot_axes(x_range, y_range, x_len, y_len, center, xticks, yticks, xlabel=None, ylabel=None,
              font_size=18):
    """Film axes with hand-placed tick labels ``[(value, text), ...]``.
    Returns ``(ax, labels)``."""
    ax = widgets.axes(x_range, y_range, x_length=x_len, y_length=y_len, shift_down=0)
    ax.move_to(center)
    xt = VGroup(*[layout.label(t, font_size=font_size, color=T.FG)
                  .next_to(ax.c2p(v, y_range[0]), DOWN, buff=0.12) for v, t in xticks])
    yt = VGroup(*[layout.label(t, font_size=font_size, color=T.FG)
                  .next_to(ax.c2p(x_range[0], v), LEFT, buff=0.12) for v, t in yticks])
    parts = [xt, yt]
    if xlabel:
        parts.append(layout.label(xlabel, font_size=font_size, color=T.FG).next_to(xt, DOWN, buff=0.12))
    if ylabel:
        parts.append(layout.label(ylabel, font_size=font_size, color=T.FG).rotate(np.pi / 2)
                     .next_to(yt, LEFT, buff=0.15))
    return ax, VGroup(*parts)


class Frame:
    """A plotting frame: a linear map from data (x, y) to the scene, with the
    axes drawn as an L at the range minima (never crossing mid-plot)."""

    def __init__(self, x0, x1, y0, y1, width, height, center):
        self.x0, self.x1, self.y0, self.y1 = x0, x1, y0, y1
        self.w, self.h = width, height
        self.c = np.array([center[0], center[1], 0.0])

    def p(self, x, y):
        u_ = (x - self.x0) / (self.x1 - self.x0) - 0.5
        v_ = (y - self.y0) / (self.y1 - self.y0) - 0.5
        return self.c + np.array([u_ * self.w, v_ * self.h, 0.0])

    def axes(self, xticks=(), yticks=(), xlabel=None, ylabel=None, font=17):
        g = VGroup()
        o = self.p(self.x0, self.y0)
        g.add(Line(o, self.p(self.x1, self.y0), color=T.MUTED, stroke_width=2))
        g.add(Line(o, self.p(self.x0, self.y1), color=T.MUTED, stroke_width=2))
        xl, yl = VGroup(), VGroup()
        for x, txt in xticks:
            a = self.p(x, self.y0)
            g.add(Line(a, a + DOWN * 0.08, color=T.MUTED, stroke_width=2))
            xl.add(layout.label(txt, font_size=font, color=T.FG).next_to(a, DOWN, buff=0.14))
        for y, txt in yticks:
            a = self.p(self.x0, y)
            g.add(Line(a, a + LEFT * 0.08, color=T.MUTED, stroke_width=2))
            yl.add(layout.label(txt, font_size=font, color=T.FG).next_to(a, LEFT, buff=0.14))
        g.add(xl, yl)
        if xlabel:
            lab = layout.label(xlabel, font_size=font + 2, color=T.FG)
            top = xl.get_bottom()[1] if len(xl) else o[1]
            lab.move_to([self.c[0], top - 0.1 - lab.height / 2, 0])
            g.add(lab)
        if ylabel:
            lab = layout.label(ylabel, font_size=font + 2, color=T.FG).rotate(PI / 2)
            left = yl.get_left()[0] if len(yl) else o[0]
            lab.move_to([left - 0.12 - lab.width / 2, self.c[1], 0])
            g.add(lab)
        return g

    def curve(self, xs, ys, color, stroke_width=3.0):
        m = VMobject(color=color, stroke_width=stroke_width)
        m.set_points_as_corners([self.p(x, y) for x, y in zip(xs, ys)])
        return m
