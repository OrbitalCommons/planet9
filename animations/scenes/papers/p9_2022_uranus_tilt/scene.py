"""Independent migrating-planet trials, including where comparison stops."""
from manim import DOWN, LEFT, UP, Create, Dot, FadeIn, FadeOut, Scene, VGroup
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2022-uranus-tilt"


class UranusTilt2022(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        runs = d["histories"]
        selected = runs[d["primary_index"]]
        colors = [P.BLUE, P.ORANGE, P.PURPLE]
        self.add(paper.scene_header(CRATE))
        archive = "recomputed" if d["archived"]["rerun"] else "archived runs"
        labels = [
            f"{archive}: step {r['config']['max_step_yr']:g} yr; migration {r['tau_myr']:.2f} Myr"
            for r in runs
        ]
        legend = VGroup(*[
            layout.label(text, font_size=16, color=color)
            for text, color in zip(labels, colors)
        ]).arrange(DOWN, buff=0.10, aligned_edge=LEFT).move_to([0, 2.5, 0])
        self.play(FadeIn(legend), run_time=0.7)
        cap = layout.say(self, "We let the planets interact while Planet9 migrates outward.")

        end = max(r["t_myr"][-1] for r in runs)
        radius = max(max(r["a9_au"]) for r in runs)
        lower = min(0, min(min(r["a9_au"]) for r in runs)) * 1.12
        ax = Plot((0, end), (lower, radius * 1.12), [0, end / 2, end],
                  [lower, (lower + radius) / 2, radius], "time  (million years)",
                  "Planet9's orbital size  (AU)", width=9.5, height=3.4,
                  centre=(0.2, 0.25), x_fmt="{:.1f}", y_fmt="{:.0f}")
        curves = VGroup(*[
            ax.curve(r["t_myr"], r["a9_au"], color, stroke_width=2.5)
            for r, color in zip(runs, colors)
        ])
        dots = VGroup(*[
            Dot(ax.p(r["t_myr"][-1], r["a9_au"][-1]), color=color, radius=0.06)
            for r, color in zip(runs, colors) if r["status"] != "completed"
        ])
        self.play(FadeIn(ax), run_time=0.5)
        self.play(Create(curves), FadeIn(dots), run_time=3.0)
        cap = layout.say(self, "Changing the numerical step changes the long-term orbital history.", cap)
        cap = layout.say(self, "Dots mark trials stopped before the planned duration.", cap)

        ax2 = Plot((0, end), (0, 180), [0, end / 2, end], [0, 60, 120, 180],
                   "time  (million years)", "Uranus' spin tilt", width=9.5,
                   height=3.4, centre=(0.2, 0.25), x_fmt="{:.1f}", y_fmt="{:g}°")
        spin = VGroup(*[
            ax2.curve(r["t_myr"], r["obliquity_deg"], color, stroke_width=2.5)
            for r, color in zip(runs, colors)
        ])
        ref = ax2.hline(d["published"]["showcase_peak_deg"], P.GREEN, stroke_width=2)
        ref_label = layout.label(
            f"paper: {d['published']['showcase_peak_deg']:.2f}° in a stable run",
            font_size=16, color=P.GREEN).next_to(ref.get_end(), UP, buff=0.10, aligned_edge=LEFT)
        ref_label.move_to([2.6, 1.2, 0])
        self.play(FadeOut(VGroup(ax, curves, dots)), FadeIn(ax2), run_time=0.7)
        cap = layout.say(self, f"The spin follows the computed orbit at {d['showcase_alpha_arcsec_yr']:.3f} arcseconds per year.", cap)
        self.play(Create(spin), Create(ref), FadeIn(ref_label), run_time=3.0)
        cap = layout.say(self, "A partial peak does not reproduce the paper's completed stable run.", cap)
        self.play(FadeOut(VGroup(ax2, spin, ref, ref_label, legend)), FadeOut(cap), run_time=0.7)

        facts = VGroup(
            layout.label(f"paper: {d['published']['showcase_peak_deg']:.2f}° over {d['duration_myr']:.0f} million years",
                         font_size=24, color=P.GREEN),
            layout.label(f"our complete trial: {selected['peak_deg'][0]:.2f}°",
                         font_size=24, color=P.ORANGE),
            layout.label("The coarser trial became unstable.", font_size=20, color=P.SUBTLE),
        ).arrange(DOWN, buff=0.45).move_to([0, 0.8, 0])
        self.play(FadeIn(facts), run_time=0.7)
        cap = layout.say(self, "The fine trial misses the paper's peak, and the long history is not converged.")
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(self, "The migrating planet drives a large tilt, but the paper's peak remains unreproduced.")
