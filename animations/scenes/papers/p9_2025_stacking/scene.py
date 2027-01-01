"""Real exposure histories separate a stacking forecast from an assumed depth."""
import numpy as np
from manim import DOWN, LEFT, Create, Dot, FadeIn, FadeOut, Line, Scene, VGroup
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2025-stacking"


class Stacking2025(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        sample, mm = d["p9"], d["mismatch"]
        self.add(paper.scene_header(CRATE))
        ax = Plot((1, 1e6), (20, 28), [1, 100, 10000, 1000000], [20, 22, 24, 26, 28],
                  "images along the correct orbit", "ideal limiting magnitude",
                  width=7.6, height=3.7, centre=(-1.8, .4), x_log=True,
                  x_fmt=lambda x: f"{x:,.0f}")
        curve = ax.curve(d["depth"]["frames"], d["depth"]["mag"], P.TEAL)
        notes = VGroup(
            layout.label("equal-depth, independent images", font_size=18, color=P.SUBTLE),
            layout.label(f"assumed single image: {d['single_depth']:.1f} mag", font_size=18),
            layout.label(f"{d['stack_frames']:,} images: {d['stacked_depth']:.1f} mag", font_size=21, color=P.TEAL),
            layout.label(f"paper: Rubin reaches {d['published']['rubin_one_night_depth']:.0f} mag", font_size=18, color=P.PURPLE),
            layout.label("in one dense observing night", font_size=18, color=P.PURPLE),
        ).arrange(DOWN, buff=.22, aligned_edge=LEFT).move_to([4.6, .8, 0])
        self.play(FadeIn(ax), FadeIn(notes), Create(curve), run_time=1.4)
        cap = layout.say(self, "Aligned images add signal while independent noise grows more slowly.")
        cap = layout.say(self, "The gain depends on the depths and number of images along each orbit.", cap)
        self.play(FadeOut(VGroup(ax, curve, notes)), FadeOut(cap), run_time=.7)

        err = np.array(mm["rate_error"]) * 1000
        ax2 = Plot((0, float(err[-1])), (0, 1), np.linspace(0, err[-1], 4), [0, .5, 1],
                   "motion error (milliarcsec per day)", "fraction of signal retained",
                   width=8.5, height=3.6, centre=(0, .4), x_fmt="{:.1f}")
        exact = ax2.curve(err, mm["retained_exact"], P.ORANGE)
        self.play(FadeIn(ax2), Create(exact), run_time=1.2)
        cap = layout.say(self, "The trial-orbit spacing controls how much signal an imperfect track loses.")
        cap = layout.say(self, "This curve assumes linear motion and a uniform observing cadence.", cap)
        self.play(FadeOut(VGroup(ax2, exact)), FadeOut(cap), run_time=.7)

        lo, hi = d["sample_plot_bounds"]
        ticks = np.linspace(lo, hi, 4)
        ax3 = Plot((lo, hi), (lo, hi), ticks, ticks,
                   "catalogue V magnitude", "equivalent V limit at the catalogue epoch",
                   width=7.0, height=3.7, centre=(-2, .4), x_fmt="{:.1f}", y_fmt="{:.1f}")
        diagonal = Line(ax3.p(lo, lo), ax3.p(hi, hi), color=P.SUBTLE, stroke_width=1.5)
        dots = VGroup(*[
            Dot(ax3.p(r["catalogue_v"], r["equivalent_v10"]), radius=.055,
                color=P.TEAL if r["within_reach"] else P.ORANGE)
            for r in sample["rows"] if r["equivalent_v10"] is not None
        ])
        low, high = sample["sampling_interval_95"]
        facts = VGroup(
            layout.label(f"{sample['sample_size']} sampled prior survivors", font_size=20),
            layout.label(f"{sample['visits']:,} real image intersections", font_size=18, color=P.SUBTLE),
            layout.label(f"{sample['reached']} reach the paper's {d['p9_sigma']:.0f}σ threshold", font_size=18, color=P.TEAL),
            layout.label(f"{sample['without_visits']} without images (not plotted)", font_size=18, color=P.ORANGE),
            layout.label(f"new share: {100*sample['newly_reachable_fraction']:.1f}%", font_size=22, color=P.TEAL),
            layout.label(f"sampling 95%: {100*low:.1f}–{100*high:.1f}%", font_size=18, color=P.SUBTLE),
            layout.label(f"paper: {100*d['published']['new']:.0f}% of all reference planets", font_size=18),
        ).arrange(DOWN, buff=.17, aligned_edge=LEFT).move_to([4.4, .5, 0])
        self.play(FadeIn(ax3), Create(diagonal), FadeIn(dots), FadeIn(facts), run_time=1.2)
        cap = layout.say(self, "We follow sampled surviving orbits through real public ZTF exposures.")
        cap = layout.say(self, "Earlier survey results select the sample; they are not new predictions.", cap)
        cap = layout.say(self, "Science-image depths do not reproduce the paper's difference-image noise.", cap)
        self.play(FadeOut(cap), run_time=.3)
        layout.show_takeaway(self, "Real exposure histories still leave a mismatch with the paper's forecast.")
