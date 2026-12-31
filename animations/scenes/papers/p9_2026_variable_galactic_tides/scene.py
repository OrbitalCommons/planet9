"""The vertical Galactic tide along the Sun's nominal orbit: our integration as
the line, the authors' tabulated series as dots, and the spread over an
ensemble of orbits as a band. Every number comes from the paper's export."""
from manim import Scene, VGroup, Dot, Create, FadeIn, FadeOut, LaggedStart
import p9_manim as P
from p9_manim import dataio, layout, paper
from p9_manim.plot import Plot

CRATE = "p9-2026-variable-galactic-tides"
UNIT = 1e15  # the axis is in 10^-15 per year^2


class VariableGalacticTides2026(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        times = [row["time_myr"] for row in d["curve"]]
        ours = [row["g_per_year2"][2] * UNIT for row in d["curve"]]
        low, high = (edge * UNIT for edge in d["ensemble"]["g3_range_per_year2"])
        top = 1.1 * max(high, max(ours))
        plot = Plot((min(times), 0), (0, top), [min(times), min(times) / 2, 0], [0, 5, 10],
                    "time before present (million years)",
                    "vertical tide G3 (10⁻¹⁵ / year²)",
                    width=9.4, height=3.0, centre=(.4, .75), y_fmt="{:.0f}")
        line = plot.curve(times, ours, P.PURPLE, stroke_width=2.4)
        self.play(FadeIn(plot), run_time=1)
        cap = layout.say(self, "As the Sun bobs through the Galactic disc, the tide on its planets rises and falls.", hold=False)
        self.play(Create(line), run_time=3)

        dots = VGroup(*[Dot(plot.p(row["time_myr"], row["g3_per_year2"] * UNIT), radius=.045, color=P.FG)
                        for row in d["published_curve"]])
        key = layout.label("line: our integration; dots: the paper's own table (Bougakov et al. 2026, CC BY 4.0)",
                           font_size=17, color=P.SUBTLE).move_to([.4, 2.95, 0])
        self.play(LaggedStart(*[FadeIn(dot) for dot in dots], lag_ratio=.02), FadeIn(key), run_time=2.5)
        cap = layout.say(self, "The authors' table of the same orbit lands on our curve for a billion years.", cap)
        note = layout.label(f"highest over lowest: {d['variation']:.2f}×; paper's table: {d['published']:.2f}×",
                            font_size=18, color=P.FG).move_to([.4, 2.55, 0])
        self.play(FadeIn(note), run_time=1)
        self.wait(1.5)

        e = d["ensemble"]
        band = plot.band(min(times), 0, low, high, P.TEAL, opacity=.14)
        spread = layout.label(f"band: {e['draws']} other orbits the Sun may have taken, {e['variation']:.1f}× in all",
                              font_size=17, color=P.TEAL).move_to([.4, 2.95, 0])
        self.play(FadeOut(key), FadeIn(band), FadeIn(spread), run_time=1.5)
        cap = layout.say(self, "The Sun's starting point is uncertain, and other possible orbits widen the range.", cap)
        cap = layout.say(self, "The paper's order of magnitude describes that spread, not this one orbit.", cap)
        self.play(FadeOut(cap), run_time=.3)
        layout.show_takeaway(self, f"The vertical tide varies {d['variation']:.2f}× along the nominal orbit; the paper's table gives {d['published']:.2f}×.", settle=1)
