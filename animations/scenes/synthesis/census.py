"""Observed perihelion rays build a dial, then change with sample membership.

Live readouts and an orange mean arrow move between the computed sample
results. A lower plot compares each endpoint to its finite-sample threshold.
"""
import numpy as np
from manim import (
    RIGHT, Arrow, Axes, Circle, Create, DashedVMobject, Dot, FadeIn, FadeOut, GrowArrow,
    LaggedStart, Line, Scene, ValueTracker, VGroup, VMobject, always_redraw, linear,
)

import p9_manim as P
from p9_manim import dataio, layout

RADIUS = 1.0
DIAL_Y = 1.5
READOUT_Y = 0.15


def rays_for(sample, centre, color=P.GREEN, rim=True):
    rays = VGroup()
    for dx, dy in sample["directions"]:
        tip = centre + RADIUS * np.array([dx, dy, 0])
        ray = VGroup(Line(centre, tip, color=color, stroke_width=2))
        if rim:
            ray.add(Dot(tip, radius=0.035, color=color))
        rays.add(ray)
    return rays


def mean_arrow(centre, vector):
    return Arrow(centre, centre + RADIUS * np.array([*vector, 0]), buff=0, color=P.ORANGE,
                 stroke_width=7, max_tip_length_to_length_ratio=0.35,
                 max_stroke_width_to_length_ratio=30).set_z_index(5)


def readout(stats, x):
    return layout.label(f"n = {stats['n']}    R = {stats['r_bar']:.3f}    "
                        f"p = {stats['rayleigh_p']:.3f}", font_size=21).move_to([x, READOUT_Y, 0])


class SynthesisCensus(Scene):
    def construct(self):
        d = dataio.section("synthesis")["census"]
        samples = d["samples"]
        self.add(layout.scene_title("SYNTHESIS", "What happens when the census changes?"))
        left_centre = np.array([-3.45, DIAL_Y, 0])
        right_centre = np.array([3.1, DIAL_Y, 0])
        left_circle = Circle(radius=RADIUS, color=P.MUTED).move_to(left_centre)
        frozen = samples[0]
        left_title = layout.label(frozen["name"], font_size=24).move_to([-3.45, 2.85, 0])
        frozen_rays = rays_for(frozen, left_centre, rim=False)
        left_arrow = mean_arrow(left_centre, frozen["mean_vector"])
        left_mean = layout.label("mean", font_size=19, color=P.ORANGE)
        left_mean.move_to(left_centre + [1.75, 0.55, 0])
        left_mean_leader = Line(left_mean.get_left() + [-0.05, 0, 0], left_arrow.get_end(),
                                color=P.ORANGE, stroke_width=1)
        cap = layout.say(self, "Each ray is one distant object's perihelion direction", hold=False)
        self.play(Create(left_circle), FadeIn(left_title))
        self.play(LaggedStart(*[Create(ray) for ray in frozen_rays], lag_ratio=0.18), run_time=3)
        cap = layout.say(self, "R measures alignment: zero is balanced, one is fully aligned",
                         cap, hold=False)
        self.play(GrowArrow(left_arrow), FadeIn(left_mean), Create(left_mean_leader), run_time=1)
        frozen_stats = frozen["stats"]
        left_stats = readout(frozen_stats, -3.45)
        self.play(FadeIn(left_stats))
        self.wait(1.2)

        n_max = d["plot_n_max"]
        axes = Axes(
            x_range=[0, n_max, 5], y_range=[0, 1, 0.5],
            x_length=9.5, y_length=1.85, tips=False,
            axis_config={"color": P.MUTED, "include_ticks": False},
        )
        axes.shift(np.array([-4.75, -2.1, 0]) - axes.c2p(0, 0))
        axis_labels = VGroup(
            layout.label("R", font_size=19).move_to(axes.c2p(0, 0.5) + [-0.55, 0, 0]),
            layout.label("sample size", font_size=18, color=P.SUBTLE)
            .move_to(axes.c2p(15, 0) + [0, -0.24, 0]),
        )
        for r in (0, 1):
            axis_labels.add(layout.label(str(r), font_size=16, color=P.SUBTLE)
                            .move_to(axes.c2p(0, r) + [-0.2, 0, 0]))
        for n in [10, 20, 30]:
            axis_labels.add(layout.label(str(n), font_size=16, color=P.SUBTLE)
                            .move_to(axes.c2p(n, 0) + [0, -0.24, 0]))
        threshold_at = {point["n"]: point["r"] for point in d["thresholds"]}
        curve = VMobject(stroke_color=P.SUBTLE, stroke_width=2.5)
        curve.set_points_as_corners([axes.c2p(n, r) for n, r in sorted(threshold_at.items())])
        threshold = DashedVMobject(curve, num_dashes=40)
        label_n = 23
        threshold_label = layout.label(
            f"p = {d['significance_alpha']:.2f} threshold", font_size=18, color=P.SUBTLE,
        ).move_to(axes.c2p(label_n, 0.78))
        threshold_leader = Line(threshold_label.get_bottom() + [0, -0.05, 0],
                                axes.c2p(label_n, threshold_at[label_n]) + [0, 0.06, 0],
                                color=P.SUBTLE, stroke_width=1)

        def endpoint(stats, name):
            dot = Dot(axes.c2p(stats["n"], stats["r_bar"]), color=P.GREEN, radius=0.075)
            lab = layout.label(name, font_size=17, color=P.GREEN).next_to(dot, RIGHT, buff=0.1)
            return dot, lab

        frozen_point, frozen_label = endpoint(frozen_stats, "frozen")
        cap = layout.say(self, "Small samples need a larger R to beat chance", cap, hold=False)
        self.play(Create(axes), FadeIn(axis_labels), run_time=0.8)
        self.play(Create(threshold), FadeIn(threshold_label), Create(threshold_leader),
                  run_time=1.2)
        self.play(FadeIn(frozen_point), FadeIn(frozen_label), run_time=0.5)
        self.wait(0.8)

        copied_dial = VGroup(left_circle, frozen_rays, left_arrow).copy()
        self.add(copied_dial)
        self.play(copied_dial.animate.shift(right_centre - left_centre), run_time=1.3)
        self.play(FadeOut(copied_dial[1]), FadeOut(copied_dial[2]), run_time=0.5)
        progress = ValueTracker(0)
        active = {"sample": samples[1]}

        def current_stats():
            prefix = active["sample"]["prefix_stats"]
            return prefix[min(int(progress.get_value() + 1e-6), len(prefix) - 1)]

        def current_tip():
            return right_centre + RADIUS * np.array([*current_stats()["mean_vector"], 0])

        right_arrow = always_redraw(
            lambda: VGroup() if current_stats()["n"] == 0
            else mean_arrow(right_centre, current_stats()["mean_vector"]))
        right_stats = always_redraw(lambda: readout(current_stats(), 3.1))
        mean_name = layout.label("mean", font_size=19, color=P.ORANGE)
        mean_name.move_to(right_centre + [1.75, 0.55, 0]).set_z_index(6)
        mean_leader = always_redraw(lambda: Line(
            mean_name.get_left() + [-0.05, 0, 0], current_tip(), color=P.ORANGE, stroke_width=1,
        ).set_z_index(4))
        self.add(right_arrow, mean_leader)
        right_title = None
        live_rays = None
        points = [(frozen_stats, frozen_point)]
        for index, sample in enumerate(samples[1:], start=1):
            if index > 1 and sample["stats"]["n"] == samples[index - 1]["stats"]["n"]:
                continue
            active["sample"] = sample
            stats = sample["stats"]
            new_rays = rays_for(sample, right_centre)
            title = layout.label(sample["name"], font_size=24).move_to([3.1, 2.85, 0])
            if index == 1:
                text = "Today's orbital cuts pick a different set of objects"
                cap = layout.say(self, text, cap, hold=False)
                self.play(FadeIn(title), FadeIn(right_stats), FadeIn(mean_name))
            else:
                text = "Adding provisional orbits tests how fragile the answer is"
                cap = layout.say(self, text, cap, hold=False)
                self.play(FadeOut(right_title), FadeIn(title), run_time=0.5)
                self.remove(live_rays)
                for ray in new_rays[len(samples[index - 1]["directions"]):]:
                    ray.set_color("#b7e68a")
            right_title = title
            # Rust exports a statistic for each actual prefix. The readouts and
            # arrow therefore describe exactly the rays currently on the dial.
            live_rays = always_redraw(lambda rays=new_rays: VGroup(*[
                ray.copy() for ray in rays[:current_stats()["n"]]
            ]))
            self.add(live_rays)
            self.play(progress.animate.set_value(stats["n"]), run_time=4, rate_func=linear)
            name = "vetted" if index == 1 else "+ provisional"
            point, point_label = endpoint(stats, name)
            points.append((stats, point))
            self.play(FadeIn(point), FadeIn(point_label), run_time=0.4)
            self.wait(0.4)

        gaps = VGroup()
        for stats, point in points:
            limit = axes.c2p(stats["n"], threshold_at[stats["n"]])
            color = P.GREEN if stats["r_bar"] > threshold_at[stats["n"]] else P.RED
            gaps.add(Line(limit, point.get_center(), color=color, stroke_width=4))
        cap = layout.say(self, "Below the dashed line, alignment fails the significance test",
                         cap, hold=False)
        self.play(LaggedStart(*[Create(gap) for gap in gaps], lag_ratio=0.5), run_time=2.0)
        self.wait(1.2)
        self.play(FadeOut(cap), run_time=0.4)
        layout.show_takeaway(
            self, "The census has weaker raw alignment than the frozen sample.", settle=1.0)
