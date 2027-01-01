"""Integer-pixel search on an explicitly labelled injected source.

The trial-response surface is computed by the reproduction crate; the paper's
real-data recovery limits remain published comparisons, not a toy-data result.
"""
from manim import Create, Dot, FadeIn, FadeOut, Rectangle, VGroup
from manim import Scene, DOWN, LEFT
from p9_manim import dataio, layout, paper, theme as T
from p9_manim.plot import Plot

CRATE = "p9-2020-tess-shiftstack"


class TessShiftstack2020(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        s = d["integer_search"]
        demo = s["injection"]
        self.add(paper.scene_header(CRATE))
        title = layout.label("Sector 18: integer total pixel shifts", font_size=23,
                             color=T.FG).move_to([0, 2.75, 0])
        plot = Plot([s["dx_bounds"][0] - 1, s["dx_bounds"][1] + 1],
                    [s["dy_bounds"][0] - 1, s["dy_bounds"][1] + 1],
                    [4, 15, 25, 35, 47], [-8, -4, 0, 4, 8],
                    "total horizontal shift (pixels)", "total vertical shift (pixels)",
                    centre=(-1.8, 0.25), width=7.8, height=4.1)
        peak = demo["peak_sum"]
        cells = VGroup()
        for track, flux in zip(demo["trial_tracks"], demo["trial_peaks"]):
            cell = Rectangle(width=plot.w / (s["dx_bounds"][1] - s["dx_bounds"][0] + 2),
                             height=plot.h / (s["dy_bounds"][1] - s["dy_bounds"][0] + 2),
                             stroke_width=0, fill_color=T.BLUE,
                             fill_opacity=0.12 + 0.88 * flux / peak)
            cell.move_to(plot.p(track["dx"], track["dy"]))
            cells.add(cell)
        notes = VGroup(
            layout.label(f"{demo['trials_executed']} coadds executed", font_size=23, color=T.BLUE),
            layout.label(f"paper: {d['published_trial_tracks']} paths", font_size=18, color=T.SUBTLE),
            layout.label("Brighter cells retain\nmore injected flux.", font_size=18, color=T.FG),
            layout.label(demo["label"].replace("; ", "\n"), font_size=17, color=T.SUBTLE),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.32).move_to([4.6, 0.65, 0])
        self.play(FadeIn(title), FadeIn(plot), run_time=0.6)
        self.play(FadeIn(cells, lag_ratio=0.001), FadeIn(notes), run_time=1.5)
        cap = layout.say(self, "Each trial shifts the images to line up a different moving object.")
        mark = Dot(plot.p(demo['recovered']['dx'], demo['recovered']['dy']),
                   radius=0.09, color=T.GREEN)
        self.play(Create(mark), run_time=0.5)
        cap = layout.say(self,
            f"Our injected source is recovered at its true shift: "
            f"{demo['recovered']['dx']} across and {demo['recovered']['dy']} vertically.", cap)
        cap = layout.say(self, "The brightest sum at each pixel forms the paper's best-ever image.", cap)
        self.play(FadeOut(VGroup(title, plot, cells, notes, mark, cap)), run_time=0.5)

        title = layout.label("Paper: recovery on real TESS images", font_size=23,
                             color=T.FG).move_to([0, 2.75, 0])
        rows = VGroup(*[layout.label(
            f"{o['name']}  —  " + ("blind recovery" if o['published_blind_recovered']
                                    else "known path only"),
            font_size=24, color=T.GREEN if o['published_blind_recovered'] else T.SUBTLE)
            for o in d['tnos']]).arrange(DOWN, aligned_edge=LEFT, buff=0.55).move_to([0, 0.8, 0])
        limit = layout.label(
            f"paper: reliable blind search at V < {d['published_blind_limit_v']:.0f}\n"
            f"within {d['published_blind_distance_au']:.0f} AU",
            font_size=22, color=T.BLUE).move_to([0, -1.3, 0])
        self.play(FadeIn(title), FadeIn(rows), FadeIn(limit), run_time=0.8)
        cap = layout.say(self, "Recovering a noiseless injection does not establish the real survey's depth.")
        cap = layout.say(self, "We have not reproduced the real-image subtraction or candidate vetting.", cap)
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(self, "The search algorithm works; real-data completeness remains untested.")
