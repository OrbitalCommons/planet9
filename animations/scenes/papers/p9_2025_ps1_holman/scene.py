"""Catalogue linking is distinct from the available brightness-only diagnostic."""
from manim import DOWN, LEFT, UP, FadeIn, FadeOut, Scene, Rectangle, VGroup
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot
CRATE = "p9-2025-ps1-holman"


class Ps1Holman2025(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        pub, summary, h = d["published"], d["summary"], d["histogram"]
        self.add(paper.scene_header(CRATE))
        facts = VGroup(
            layout.label(f"paper: {pub['exposures']:,} exposures", font_size=27, color=P.BLUE),
            layout.label(f"paper: {pub['objects']:,} objects, including {pub['new_objects']:,} new ones",
                         font_size=25, color=P.GREEN),
            layout.label("Synthetic detections test the catalogue-linking pipeline.", font_size=20, color=P.SUBTLE),
        ).arrange(DOWN, buff=.35).move_to([0, .7, 0])
        self.play(FadeIn(facts), run_time=.8)
        cap = layout.say(self, "The search links catalogue detections across nights rather than stacking images.")
        cap = layout.say(self, "Its recovery model depends on where and when each object could be detected.", cap)
        ymax = max(h["counts"]) * 1.15
        ax = Plot((h["v_min"], h["v_max"]), (0, ymax),
                  [h["v_min"], (h["v_min"] + h["v_max"]) / 2, h["v_max"]],
                  [0, ymax / 2, ymax], "apparent V magnitude", "reference planets per bin",
                  width=9.5, height=3.5, centre=(.2, .3), x_fmt="{:.1f}", y_fmt="{:.0f}")
        def bars(counts, color, opacity):
            out = VGroup()
            for x, n in zip(h["v_centres"], counts):
                if n == 0:
                    continue
                a, b = ax.p(x - h["bin_width"] / 2, 0), ax.p(x + h["bin_width"] / 2, n)
                out.add(Rectangle(width=b[0]-a[0], height=b[1]-a[1], stroke_width=0,
                                  fill_color=color, fill_opacity=opacity).move_to((a+b)/2))
            return out
        all_bars = bars(h["counts"], P.SUBTLE, .4)
        screened = bars(h["above_half_counts"], P.BLUE, .8)
        legend = VGroup(layout.label("all original reference planets", font_size=18, color=P.SUBTLE),
                        layout.label("above the assumed brightness threshold", font_size=18, color=P.BLUE))
        legend.arrange(DOWN, buff=.10, aligned_edge=LEFT).move_to([0, 2.5, 0])
        self.play(FadeOut(facts), FadeIn(ax), FadeIn(all_bars), FadeIn(legend), run_time=.8)
        cap = layout.say(self, f"We compute brightness for the original {summary['n']:,} reference planets.", cap)
        self.play(FadeIn(screened), run_time=1)
        cap = layout.say(self, "A uniform brightness screen omits the missing exposures and linking model.", cap)
        self.play(FadeOut(VGroup(ax, all_bars, screened, legend)), FadeOut(cap), run_time=.7)
        result = VGroup(
            layout.label(f"paper: {100*d['published_fraction']:.3f}% above its linking threshold",
                         font_size=23, color=P.GREEN),
            layout.label(f"brightness screen: {100*summary['above_half_fraction']:.2f}%",
                         font_size=25, color=P.BLUE),
            layout.label("These are different tests.", font_size=22, color=P.SUBTLE),
        ).arrange(DOWN, buff=.35).move_to([0, .7, 0])
        self.play(FadeIn(result), run_time=.7)
        cap = layout.say(self, "This brightness calculation does not reproduce the paper's discovery probability.")
        cap = layout.say(self, "Shared data prevent treating these searches as independent exclusions.", cap)
        self.play(FadeOut(cap), run_time=.3)
        layout.show_takeaway(self, "The trained recovery model is still needed to reproduce this search.")
