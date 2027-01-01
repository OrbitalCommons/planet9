"""Six probability bars build on one scale, exposing changes of model.

The film's survey chain grows in place. A Cassini bracket changes only the
phase weighting, then the planning hull is isolated for the following act.
"""
from manim import (
    LEFT, Create, DashedLine, FadeIn, FadeOut, GrowFromEdge, Line, Rectangle, Scene,
    SurroundingRectangle, VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout

X_START, WIDTH = -2.4, 7.6
BAR_H = 0.3


def split_bars(fraction, y):
    """The ruled-out (red) and still-viable (teal) parts of one row."""
    excluded = Rectangle(
        width=max(WIDTH * fraction, 0.01), height=BAR_H, stroke_width=0,
        fill_color=P.RED, fill_opacity=0.85,
    ).move_to([X_START + WIDTH * fraction / 2, y, 0])
    surviving = Rectangle(
        width=max(WIDTH * (1 - fraction), 0.01), height=BAR_H, stroke_width=0,
        fill_color=P.TEAL, fill_opacity=0.5,
    ).move_to([X_START + WIDTH * (1 + fraction) / 2, y, 0])
    return excluded, surviving


def value_label(fraction, y, color=P.FG):
    lab = layout.label(f"{100 * fraction:.1f}%", font_size=21, color=color)
    return lab.move_to([X_START + WIDTH + 0.2, y, 0], aligned_edge=LEFT)


def probability_row(label, fraction, y):
    name = layout.label(label, font_size=21)
    name.move_to([-6.45, y, 0], aligned_edge=LEFT)
    excluded, surviving = split_bars(fraction, y)
    return VGroup(name, excluded, surviving, value_label(fraction, y))


def grow(scene, row, run_time=1.0):
    scene.play(FadeIn(row[0]), GrowFromEdge(row[1], LEFT), GrowFromEdge(row[2], LEFT),
               FadeIn(row[3]), run_time=run_time)


class SynthesisFourNumbers(Scene):
    def construct(self):
        d = dataio.section("synthesis")["four_numbers"]
        self.add(layout.scene_title("SYNTHESIS", "What changes the fraction ruled out?"))
        axis_y = 2.62
        axis = Line([X_START, axis_y, 0], [X_START + WIDTH, axis_y, 0], color=P.MUTED)
        ticks = VGroup()
        for fraction in [0, 0.25, 0.5, 0.75, 1]:
            x = X_START + WIDTH * fraction
            ticks.add(Line([x, axis_y - 0.05, 0], [x, axis_y + 0.05, 0], color=P.MUTED))
            ticks.add(layout.label(f"{100 * fraction:.0f}%", font_size=17, color=P.SUBTLE)
                      .move_to([x, axis_y + 0.25, 0]))
        legend = VGroup()
        for text, color, opacity in [("ruled out", P.RED, 0.85), ("still viable", P.TEAL, 0.5)]:
            swatch = Rectangle(width=0.3, height=0.2, stroke_width=0, fill_color=color,
                               fill_opacity=opacity)
            legend.add(VGroup(swatch, layout.label(text, font_size=18, color=color))
                       .arrange(buff=0.12))
        legend.arrange(buff=0.4).move_to([-6.45, axis_y + 0.2, 0], aligned_edge=LEFT)
        self.play(Create(axis), FadeIn(ticks), FadeIn(legend), run_time=0.8)

        captions = [
            "A search hull blends five orbit studies into one search region",
            "The BB21 planet population through the same surveys gives more",
            "Orienting the orbits and modelling crowded fields moves it again",
            "Published searches report their own figure from recovery tests",
        ]
        labels = [d["rows"][0]["name"], "BB21 population", "Crowding model", "Published searches"]
        cap = None
        rows = VGroup()
        for i, (row_data, label, caption) in enumerate(zip(d["rows"], labels, captions)):
            row = probability_row(label, row_data["fraction"], 2.05 - i * 0.66)
            cap = layout.say(self, caption, cap, hold=False)
            grow(self, row)
            rows.add(row)
            self.wait(1.6)

        chain_y = -0.75
        chain_steps = d["film_chain"]
        chain = probability_row("Film survey chain", chain_steps[0]["fraction"], chain_y)
        step_name = layout.label(chain_steps[0]["label"], font_size=18, color=P.RED)
        step_name.move_to([-6.45, chain_y - 0.33, 0], aligned_edge=LEFT)
        cap = layout.say(self, "The film's own survey chain adds one survey at a time", cap,
                         hold=False)
        grow(self, chain)
        self.play(FadeIn(step_name), run_time=0.4)
        self.wait(0.6)
        for step in chain_steps[1:]:
            excluded, surviving = split_bars(step["fraction"], chain_y)
            next_name = layout.label(step["label"], font_size=18, color=P.RED)
            next_name.move_to(step_name, aligned_edge=LEFT)
            next_value = value_label(step["fraction"], chain_y)
            self.play(FadeOut(step_name), FadeOut(chain[3]), run_time=0.25)
            self.play(chain[1].animate.become(excluded), chain[2].animate.become(surviving),
                      FadeIn(next_name), FadeIn(next_value), run_time=1.0)
            chain.remove(chain[3])
            chain.add(next_value)
            step_name = next_name
            self.wait(0.6)

        hull_fraction = d["rows"][0]["fraction"]
        weighted = d["nu_weighted"]
        weighted_y = -1.7
        weighted_row = probability_row("Cassini weighting", weighted, weighted_y)
        hull_x = X_START + WIDTH * hull_fraction
        marker = DashedLine([hull_x, rows[0][1].get_bottom()[1], 0],
                            [hull_x, weighted_y - 0.32, 0], color=P.ORANGE, stroke_width=2)
        shift = Line([hull_x, weighted_y - 0.32, 0],
                     [X_START + WIDTH * weighted, weighted_y - 0.32, 0],
                     color=P.ORANGE, stroke_width=4)
        cap = layout.say(self, "Weighting the same hull toward Cassini's preferred phase moves it",
                         cap, hold=False)
        self.play(Create(marker), run_time=0.8)
        grow(self, weighted_row, run_time=1.2)
        self.play(Create(shift), run_time=0.8)
        self.wait(1.2)

        highlight = SurroundingRectangle(rows[2], color=P.ORANGE, buff=0.12)
        cap = layout.say(self, "The space plan uses the oriented orbits and crowded-field model", cap,
                         hold=False)
        self.play(
            VGroup(rows[0], rows[1], rows[3]).animate.set_opacity(0.25), chain.animate.set_opacity(0.25),
            step_name.animate.set_opacity(0.25), weighted_row.animate.set_opacity(0.25),
            marker.animate.set_opacity(0.25), shift.animate.set_opacity(0.25),
            Create(highlight), run_time=1.2,
        )
        self.wait(1.2)
        self.play(FadeOut(cap), run_time=0.4)
        layout.show_takeaway(
            self, f"The space plan uses {100 * d['rows'][2]['fraction']:.1f}% ruled out, "
                  f"while the search hull gives {100 * hull_fraction:.1f}%.", settle=1.0)
