"""Physical-time footprints, with the reduced initial populations made explicit."""
import numpy as np
from manim import Create, FadeIn, FadeOut, Line, Scene, VGroup

import p9_manim as P
from p9_manim import dataio, layout, paper, plot, timing

CRATE = "p9-2021-oort-cloud"


class OortCloud2021(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        ioc, disk, cuts = d["ioc"], d["disk"], d["cuts"]
        self.add(paper.scene_header(CRATE))
        top = max(max(ioc["n_observable"]), max(disk["n_observable"]), 1)
        ystep = max(1, 5 * np.ceil(top / 25))
        ymax = ystep * np.ceil(top / ystep)
        axes = plot.Plot([0, d["paper_duration_gyr"]], [0, ymax],
                         np.arange(0, d["paper_duration_gyr"] + 0.1, 1),
                         np.arange(0, ymax + ystep / 2, ystep), "elapsed time (Gyr)",
                         "bodies meeting orbital cuts", width=8.0, height=3.6,
                         centre=(-1.65, 0.65))
        late = axes.band(cuts["time_min_gyr"], d["paper_duration_gyr"], 0, ymax,
                         P.TEAL, opacity=0.10)
        curve_ioc = axes.curve(ioc["times_gyr"], ioc["n_observable"], color=P.TEAL)
        curve_disk = axes.curve(disk["times_gyr"], disk["n_observable"], color=P.ORANGE)
        labels = VGroup(
            layout.label("Recomputed physical runs" if d["archived"]["rerun"] else "Archived physical runs", font_size=17, color=P.SUBTLE),
            layout.label(f"{ioc['n_initial']} synthetic cloud bodies", font_size=18, color=P.TEAL),
            layout.label(f"{disk['n_initial']} disk bodies", font_size=18, color=P.ORANGE),
            layout.label(f"a > {cuts['a_min_au']:.0f} AU", font_size=18),
            layout.label(f"{cuts['q_min_au']:.0f} < q < {cuts['q_max_au']:.0f} AU", font_size=18),
            layout.label(f"i < {cuts['i_max_deg']:.0f}°", font_size=18),
            layout.label("Passing stars omitted", font_size=17, color=P.SUBTLE),
        ).arrange(np.array([0., -1., 0.]), buff=0.24).move_to([4.65, 0.9, 0])
        self.play(FadeIn(axes), FadeIn(late), FadeIn(labels))
        cap = layout.say(self, f"We follow each population for {ioc['duration_gyr']:.1f} billion years, as in the paper", hold=False)
        self.play(Create(curve_ioc), Create(curve_disk), run_time=3.0)
        timing.hold_to_read(self, cap, settle=0.2)
        cap = layout.say(self, f"Only qualifying time samples after {cuts['time_min_gyr']:.0f} billion years enter the comparison", cap)
        self.play(FadeOut(VGroup(axes, late, curve_ioc, curve_disk, labels, cap)))

        groups = []
        shared_hmax = max(0.1, np.ceil(max(max(ioc["histogram_fraction"]), max(disk["histogram_fraction"])) * 10) / 10)
        for key, run, centre, color, title in [
            ("f_varpi_ioc", ioc, -3.25, P.TEAL, "Synthetic Oort cloud (context)"),
            ("f_varpi_scattered", disk, 3.5, P.ORANGE, "Scattered disk"),
        ]:
            hist = run["histogram_fraction"]
            hmax = shared_hmax
            panel = plot.Plot([-180, 180], [0, hmax], [-180, -90, 0, 90, 180],
                              np.linspace(0, hmax, 3), "angle from Planet Nine (degrees)",
                              "fraction of time samples", width=5.1, height=2.65,
                              centre=(centre, 0.8), y_fmt="{:.2f}")
            bars = VGroup(*[Line(panel.p(x, 0), panel.p(x, y), color=color, stroke_width=7)
                            for x, y in zip(run["histogram_centres_deg"], hist) if y > 0])
            away = VGroup(panel.band(-180, -90, 0, hmax, color, opacity=0.10),
                          panel.band(90, 180, 0, hmax, color, opacity=0.10))
            heading = layout.label(title, font_size=21, color=color, weight="BOLD").move_to([centre, 2.6, 0])
            fraction = "no qualifying samples" if run["fraction"] is None else f"{100*run['fraction']:.1f}% anti-aligned"
            value = layout.label(f"{fraction}  |  paper: {100*d['published'][key]:.0f}%",
                                 font_size=18, color=color).move_to([centre, -1.65, 0])
            count = layout.label(f"{run['n_footprints']:,} samples from {run['n_distinct_observable']} bodies",
                                 font_size=17, color=P.SUBTLE).move_to([centre, -2.0, 0])
            groups.append(VGroup(panel, away, bars, heading, value, count))
        self.play(FadeIn(groups[0]), FadeIn(groups[1]))
        cap = layout.say(self, "The shaded angles point away from Planet Nine", hold=False)
        timing.hold_to_read(self, cap, settle=0.2)
        sensitivity = ioc["leave_one_body_out_range"]
        if sensitivity is not None:
            cap = layout.say(self, f"Removing one cloud body shifts the fraction between {100*sensitivity[0]:.0f}% and {100*sensitivity[1]:.0f}%", cap)
        else:
            cap = layout.say(self, "Repeated samples from one body are not independent evidence", cap)
        cap = layout.say(self, "These limited populations are context, not a verified paper reproduction", cap)
        self.play(FadeOut(cap))
        layout.show_takeaway(self, "Compare time footprints, not just the surviving end states.", settle=1.0)
