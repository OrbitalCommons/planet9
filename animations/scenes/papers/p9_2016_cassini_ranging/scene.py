"""Later Cassini residuals and the sensitivity of a partial orbit fit."""
from manim import DOWN, LEFT, UP, Create, Dot, FadeIn, FadeOut, Scene, VGroup
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2016-cassini-ranging"


class CassiniRanging2016(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        groups = d["observations"]
        colors = [P.BLUE, P.ORANGE, P.PURPLE]
        names = ["navigation", "Titan flybys", "Grand Finale"]
        years = [x for g in groups for x in g["year"]]
        residuals = [x for g in groups for x in g["residual_two_way_m"]]
        lo, hi = min(years), max(years)
        ylim = max(abs(x) for x in residuals) * 1.15
        ax = Plot((lo, hi), (-ylim, ylim), [lo, (lo + hi) / 2, hi],
                  [-ylim, 0, ylim], "observation year", "two-way range residual (m)",
                  width=9.5, height=3.5, centre=(0.2, 0.3), x_fmt="{:.1f}", y_fmt="{:.0f}")
        dots = VGroup(*[VGroup(*[
            Dot(ax.p(x, y), color=color, radius=0.025)
            for x, y in zip(g["year"], g["residual_two_way_m"])
        ]) for g, color in zip(groups, colors)])
        legend = VGroup(*[layout.label(name, font_size=17, color=c)
                          for name, c in zip(names, colors)]).arrange(DOWN, buff=0.08, aligned_edge=LEFT)
        legend.move_to([3.8, 2.35, 0])
        self.play(FadeIn(ax), run_time=0.6)
        self.play(FadeIn(dots), FadeIn(legend), run_time=1.2)
        cap = layout.say(self, f"These {d['n']} Cassini measurements are residuals from a later orbit solution.")
        cap = layout.say(self, "They measure the round-trip range left unexplained by INPOP19a.", cap)

        fits = [d["equal_points"], d["equal_groups"], d["earlier"]]
        labels = ["equal point weights", "equal group weights",
                  f"epochs through {fits[2]['config']['through_year']:.1f}"]
        xlo, xhi = d["display_window_deg"]
        values = [y for f in fits for x, y in zip(f["true_anomaly_deg"], f["fitted_rms_two_way_m"])
                  if xlo <= x <= xhi]
        ymin, ymax = min(values) * 0.9, max(values) * 1.1
        bx = Plot((xlo, xhi), (ymin, ymax), [xlo, (xlo + xhi) / 2, xhi],
                  [ymin, (ymin + ymax) / 2, ymax], "Planet9's position along its orbit",
                  "residual RMS (m); lower fits better", width=9.5, height=3.5,
                  centre=(0.2, 0.3), x_fmt="{:g}°", y_fmt="{:.1f}")
        curves = VGroup(*[bx.curve(
            [x for x in f["true_anomaly_deg"] if xlo <= x <= xhi],
            [y for x, y in zip(f["true_anomaly_deg"], f["fitted_rms_two_way_m"]) if xlo <= x <= xhi],
            c, stroke_width=2.5) for f, c in zip(fits, colors)])
        markers = VGroup(*[Dot(bx.p(f["best_nu_deg"], f["best_rms_two_way_m"]),
                              color=c, radius=0.07) for f, c in zip(fits, colors)])
        new_legend = VGroup(*[layout.label(f"{label}: {f['best_nu_deg']:.0f}°", font_size=17, color=c)
                             for f, label, c in zip(fits, labels, colors)])
        new_legend.arrange(DOWN, buff=0.09, aligned_edge=LEFT).move_to([0, 2.45, 0])
        self.play(FadeOut(VGroup(ax, dots, legend)), FadeIn(bx), FadeIn(new_legend), run_time=0.7)
        self.play(Create(curves), FadeIn(markers), run_time=2)
        cap = layout.say(self, "We fit Earth and Saturn's starting states while adding the distant planet's tug.", cap)
        cap = layout.say(self, "Changing the observing window shifts the preferred position along the orbit.", cap)
        self.play(FadeOut(VGroup(bx, curves, markers, new_legend)), FadeOut(cap), run_time=0.7)
        facts = VGroup(
            layout.label(f"paper's full fit: {d['published']['favored_deg']:.1f}°", font_size=25, color=P.GREEN),
            layout.label(f"our later-data fit: {fits[0]['best_nu_deg']:.0f}°", font_size=25, color=P.BLUE),
            layout.label(f"earlier observing window: {fits[2]['best_nu_deg']:.0f}°", font_size=23, color=P.PURPLE),
        ).arrange(DOWN, buff=0.35).move_to([0, 0.65, 0])
        self.play(FadeIn(facts), run_time=0.7)
        cap = layout.say(self, "Different residuals and a partial orbit fit prevent a direct test of the paper.")
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(self, "The apparent agreement depends on which measurements enter the fit.")
