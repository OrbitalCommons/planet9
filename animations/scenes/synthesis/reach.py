"""A predicted distance band is crossed by growing survey reach bars.

The deepest bars then give way to three measured exclusion fractions: seeing
farther does not mean ruling out more of the predicted planet population. Sky
coverage, shown beside reach, is what separates them.
"""
from manim import (
    LEFT, AnimationGroup, Create, Dot, FadeIn, FadeOut, GrowFromEdge, LaggedStart,
    Line, Rectangle, Scene, Succession, VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout

SELECTED = ["ZTF", "Pan-STARRS1 3pi", "DES"]
ROW_Y = [1.5, 0.2, -1.1]
REACH_X, REACH_W = -3.7, 2.3
SKY_X, SKY_W = 0.0, 1.9
EXCL_X, EXCL_W = 3.0, 2.9


def bar(x0, width, y, color, height=0.34, opacity=0.9):
    return Rectangle(width=max(width, 0.01), height=height, stroke_width=0,
                     fill_color=color, fill_opacity=opacity).move_to([x0 + width / 2, y, 0])


class SynthesisReach(Scene):
    def construct(self):
        d = dataio.section("synthesis")["reach"]
        self.add(layout.scene_title("SYNTHESIS", "Depth reach is only the beginning"))
        x_start, plot_width = -2.8, 8.0

        def x(distance):
            return x_start + plot_width * distance / d["plot_max_au"]

        low, median, high = d["distance_quantiles_au"]
        q_lo, _, q_hi = d["quantile_percent"]
        band = Rectangle(
            width=x(high) - x(low), height=4.3, stroke_width=0,
            fill_color=P.BLUE, fill_opacity=0.16,
        ).move_to([(x(low) + x(high)) / 2, 0.35, 0])
        band_name = layout.label(f"Predicted Planet Nine distance ({q_lo}-{q_hi}%)",
                                 font_size=20, color=P.BLUE)
        band_name.move_to([1.2, 2.85, 0])
        band_leader = Line(band_name.get_left() + [-0.05, 0, 0], [x(median), 2.55, 0],
                           color=P.BLUE, stroke_width=1.5)
        axis = Line([x_start, -2.05, 0], [x(d["plot_max_au"]), -2.05, 0], color=P.MUTED)
        ticks = VGroup()
        for distance in d["distance_ticks_au"]:
            tick = Line([x(distance), -2.0, 0], [x(distance), -2.1, 0], color=P.MUTED)
            label = layout.label(str(distance), font_size=16, color=P.SUBTLE)
            label.move_to([x(distance), -2.32, 0])
            ticks.add(tick, label)
        unit = layout.label("AU", font_size=16, color=P.SUBTLE).move_to([5.75, -2.32, 0])
        distance_axis = VGroup(axis, ticks, unit)
        self.play(Create(axis), FadeIn(ticks), FadeIn(unit), run_time=0.8)
        cap = layout.say(self, "The blue band is where BB21 expects Planet Nine to be",
                         hold=False)
        self.play(GrowFromEdge(band, LEFT), Create(band_leader), FadeIn(band_name), run_time=1.5)
        self.wait(1.0)

        surveys = sorted(d["surveys"], key=lambda survey: survey["reach_au"])
        rows, bars, values = {}, {}, {}
        arrivals = []
        for index, survey in enumerate(surveys):
            name = survey["name"]
            y = 2.2 - index * 0.31
            color = P.TEAL if survey["status"] == "forecast" else P.PURPLE
            short_name = name.replace("Rubin/LSST", "Rubin")
            name_text = layout.label(short_name, font_size=17, color=color)
            name_text.move_to([-6.4, y, 0], aligned_edge=LEFT)
            reach_bar = Rectangle(
                width=x(survey["reach_au"]) - x_start, height=0.17,
                stroke_width=0, fill_color=color, fill_opacity=0.9,
            ).move_to([(x_start + x(survey["reach_au"])) / 2, y, 0])
            value = layout.label(f"{survey['reach_au']:.0f}", font_size=17, color=color)
            value.move_to([6.1, y, 0])
            row = VGroup(name_text, reach_bar, value)
            bar_growth = GrowFromEdge(reach_bar, LEFT)
            if survey["reach_au"] >= high:
                bright_tip = Dot([x(survey["reach_au"]), y, 0], radius=0.045, color=P.FG)
                row.add(bright_tip)
                bar_growth = Succession(bar_growth, FadeIn(bright_tip))
            arrivals.append(AnimationGroup(FadeIn(name_text), bar_growth, FadeIn(value)))
            rows[name], bars[name], values[name] = row, reach_bar, value
        cap = layout.say(self, f"How far each survey could see a {d['mass_earth']:.1f} "
                         "Earth-mass planet", cap, hold=False)
        self.play(LaggedStart(*arrivals, lag_ratio=0.18), run_time=5)
        cap = layout.say(self, "White tips reach past the whole band; teal bars are forecasts",
                         cap, hold=False)
        self.play(*[bars[name].animate.set_fill(opacity=0.45) for name in bars
                    if name not in SELECTED], run_time=1.5)
        self.wait(1.0)

        # Beat 3: three surveys, side by side on reach, sky covered, and the
        # fraction of BB21's predicted planets each one rules out.
        by_name = {survey["name"]: survey for survey in surveys}
        longest = max(by_name[name]["reach_au"] for name in SELECTED)
        cap = layout.say(self, "How much of the predicted population does each survey rule out?",
                         cap, hold=False)
        others = VGroup(*[row for name, row in rows.items() if name not in SELECTED])
        self.play(
            FadeOut(others), FadeOut(band), FadeOut(band_name), FadeOut(band_leader),
            FadeOut(distance_axis), *[FadeOut(values[name]) for name in SELECTED],
            *[FadeOut(row[3]) for name, row in rows.items() if name in SELECTED and len(row) > 3],
            run_time=0.8,
        )
        moves, reach_texts = [], VGroup()
        for name, y in zip(SELECTED, ROW_Y):
            survey = by_name[name]
            target = bar(REACH_X, REACH_W * survey["reach_au"] / longest, y, P.PURPLE)
            moves += [rows[name][0].animate.scale(22 / 17).move_to([-6.4, y, 0], aligned_edge=LEFT),
                      bars[name].animate.become(target)]
            reach_texts.add(layout.label(f"{survey['reach_au']:.0f} AU", font_size=20,
                                         color=P.PURPLE).next_to(target, buff=0.12))
        headers = VGroup(
            layout.label("reach", font_size=20, color=P.FG)
            .move_to([REACH_X + REACH_W / 2, 2.4, 0]),
            layout.label("sky covered", font_size=20, color=P.FG)
            .move_to([SKY_X + SKY_W / 2, 2.4, 0]),
            layout.label("predicted planets excluded", font_size=20, color=P.FG)
            .move_to([EXCL_X + EXCL_W / 2, 2.4, 0]),
        )
        rules = VGroup(*[
            Line([x0, -1.65, 0], [x0 + w, -1.65, 0], color=P.MUTED, stroke_width=1.5)
            for x0, w in [(SKY_X, SKY_W), (EXCL_X, EXCL_W)]
        ])
        rule_ticks = VGroup()
        for x0, w in [(SKY_X, SKY_W), (EXCL_X, EXCL_W)]:
            for frac in (0, 1):
                rule_ticks.add(layout.label(f"{100 * frac:.0f}%", font_size=16, color=P.SUBTLE)
                               .move_to([x0 + w * frac, -1.9, 0]))
        self.play(*moves, FadeIn(headers[0]), run_time=1.2)
        self.play(LaggedStart(*[FadeIn(t) for t in reach_texts], lag_ratio=0.3), run_time=0.9)

        sky_bars, sky_texts = VGroup(), VGroup()
        excl_bars, excl_texts = VGroup(), VGroup()
        for name, y in zip(SELECTED, ROW_Y):
            survey = by_name[name]
            sky = bar(SKY_X, SKY_W * survey["sky_fraction"], y, P.PURPLE, opacity=0.6)
            sky_bars.add(sky)
            sky_texts.add(layout.label(f"{100 * survey['sky_fraction']:.0f}%", font_size=20,
                                       color=P.PURPLE).next_to(sky, buff=0.12))
            fraction = d["exclusions"][name]
            excl = bar(EXCL_X, EXCL_W * fraction, y, P.RED, opacity=0.85)
            excl_bars.add(excl)
            excl_texts.add(layout.label(f"{100 * fraction:.1f}%", font_size=22, color=P.RED)
                           .next_to(excl, buff=0.12))
        self.play(FadeIn(headers[2]), Create(rules[1]), FadeIn(rule_ticks[2:]), run_time=0.6)
        self.play(LaggedStart(*[GrowFromEdge(b, LEFT) for b in excl_bars], lag_ratio=0.35),
                  run_time=1.8)
        self.play(LaggedStart(*[FadeIn(t) for t in excl_texts], lag_ratio=0.3), run_time=0.9)
        des = by_name["DES"]
        cap = layout.say(self, f"DES sees farthest but covers only {100 * des['sky_fraction']:.0f}% "
                         "of the sky", cap, hold=False)
        self.play(FadeIn(headers[1]), Create(rules[0]), FadeIn(rule_ticks[:2]), run_time=0.6)
        self.play(LaggedStart(*[GrowFromEdge(b, LEFT) for b in sky_bars], lag_ratio=0.35),
                  run_time=1.8)
        self.play(LaggedStart(*[FadeIn(t) for t in sky_texts], lag_ratio=0.3), run_time=0.9)
        self.wait(1.0)
        self.play(FadeOut(cap), run_time=0.4)
        layout.show_takeaway(
            self, "DES reaches farther than ZTF, but excludes fewer predicted planets.", settle=1.0)
