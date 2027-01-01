"""Integrated force checks; the magnetic upper bound alone is graded."""

from manim import Scene, VGroup, Create, FadeIn, FadeOut
import p9_manim as P
from p9_manim import dataio, layout, paper, timing
from p9_manim.plot import Plot

CRATE = "p9-2023-small-spacecraft"


class SmallSpacecraft2023(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        rows = d["integrated"]["forces"]
        speeds = [r["speed_au_year"] for r in rows]
        pl = Plot(
            (10, 70),
            (1e-14, 1e-6),
            [15, 30, 45, 60],
            [1e-13, 1e-11, 1e-9, 1e-7],
            "probe speed (AU/year)",
            "integrated angular deflection (radians)",
            width=8.2,
            height=3.7,
            centre=(0.4, 0.35),
            y_log=True,
            y_fmt="{:.0e}",
        )
        signal = pl.curve(speeds, [r["signal_rad"] for r in rows], P.ORANGE)
        magnetic = pl.curve(speeds, [r["magnetic_rad"] for r in rows], P.BLUE)
        limit = pl.hline(d["threshold_rad"], P.PURPLE)
        key = layout.label(
            "planet: orange     magnetic force: blue     paper threshold: purple",
            font_size=18,
            color=P.SUBTLE,
        ).move_to([0, 2.85, 0])
        self.play(FadeIn(pl), FadeIn(key))
        cap = layout.say(
            self,
            "We integrate the probe's deflection under a planet and an interstellar magnetic force.",
            hold=False,
        )
        self.play(Create(signal), Create(magnetic), Create(limit), run_time=2.0)
        timing.hold_to_read(self, cap, settle=0.5)
        cap = layout.say(
            self, "Magnetic deflection stays below the paper's tracking threshold.", cap
        )
        bound = layout.label(
            f"largest magnetic deflection: {d['maximum_magnetic_rad']:.2e} rad; "
            f"paper limit: {d['threshold_rad']:.0e} rad",
            font_size=18,
            color=P.SUBTLE,
        ).move_to([0, -2.05, 0])
        self.play(FadeIn(bound))
        timing.hold_to_read(self, bound, settle=0.5)
        self.play(FadeOut(VGroup(pl, signal, magnetic, limit, key, bound, cap)))

        pl = Plot(
            (10, 70),
            (0.5, 1.2),
            [15, 30, 45, 60],
            [0.6, 0.8, 1.0, 1.2],
            "probe speed (AU/year)",
            "three-body / two-body deflection",
            width=8.2,
            height=3.7,
            centre=(0.4, 0.35),
        )
        all_rows = d["integrated"]["three_body"]
        impacts = sorted({r["impact_au"] for r in all_rows})
        curves, labels = VGroup(), VGroup()
        for j, (case, impact, color) in enumerate(
            [
                ("A", impacts[0], P.ORANGE),
                ("B", impacts[0], P.GREEN),
                ("B", impacts[1], P.BLUE),
            ]
        ):
            selected = [
                r for r in all_rows if r["case"] == case and r["impact_au"] == impact
            ]
            curves.add(
                pl.curve(
                    [r["speed_au_year"] for r in selected],
                    [r["three_over_two"] for r in selected],
                    color,
                )
            )
            labels.add(
                layout.label(
                    f"case {case}, {impact:g} AU", font_size=18, color=color
                ).move_to([-3.6 + 3.6 * j, 2.85, 0])
            )
        unity = pl.hline(1.0, P.SUBTLE)
        self.play(FadeIn(pl), FadeIn(labels), Create(unity))
        cap = layout.say(
            self,
            "The Sun changes the planet's motion, and the flyby geometry changes the deflection.",
            hold=False,
        )
        self.play(Create(curves), run_time=2)
        timing.hold_to_read(self, cap, settle=0.5)
        cap = layout.say(
            self,
            f"Case B at {impacts[1]:g} AU partly misses the paper's ordering; the drag speed trend also differs.",
            cap,
        )
        self.play(FadeOut(cap))
        layout.show_takeaway(
            self,
            "The magnetic bound is reproduced; some other force trends still differ.",
            settle=1.2,
        )
