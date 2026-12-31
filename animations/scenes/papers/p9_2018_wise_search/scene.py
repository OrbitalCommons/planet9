"""Observed tile geometry and explicitly limited infrared scenarios."""
from manim import Scene, VGroup, Create, FadeIn, FadeOut, Dot, DOWN, RIGHT, UP
from p9_manim import dataio, layout, paper, sky, theme as T
from p9_manim.plot import Plot

CRATE = "p9-2018-wise-search"


class WiseSearch2018(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        mask = d["mask"]
        m = sky.SkyMap(width=9.5, dec_range=(-90, 90), centre=(-1.1, .5, 0))
        ecl, gal = m.reference_curves()
        whole = m.dec_band(-90, 90, opacity=.18)
        omitted = m.cells(mask["ra_centres"], mask["dec_centres"], mask["masked"],
                          color=T.RED, vmax=1, max_opacity=.5, floor=.5)
        note = VGroup(
            layout.label("tile union", font_size=20, color=T.FG),
            layout.label(f"{100*d['sky_fraction']:.2f}%", font_size=29, color=T.BLUE),
            layout.label(f"paper: {100*d['published_sky_fraction']:.1f}%",
                         font_size=18, color=T.SUBTLE),
            layout.label("red: outside\nthe tile union", font_size=17, color=T.RED),
        ).arrange(DOWN, buff=.2)
        note.next_to(m.frame, RIGHT, buff=.3).align_to(m.frame, UP)
        self.play(FadeIn(m), FadeIn(whole), Create(ecl), Create(gal), run_time=.8)
        self.play(FadeIn(omitted), FadeIn(note), run_time=1.0)
        cap = layout.say(self, "The search omits polar regions and crowded parts of the sky.")
        cap = layout.say(self,
            f"Counting overlaps once gives {100*d['sky_fraction']:.2f}% of the sky.", cap)
        cap = layout.say(self, "Small galaxy masks and exact tile ownership remain unreproduced.", cap)
        self.play(FadeOut(VGroup(m, whole, ecl, gal, omitted, note, cap)), run_time=.4)

        c = d["curve"]
        depth = d["published_depth_w1"]
        plot = Plot([100, 1100], [23, 12], [200, 400, 600, 800, 1000],
                    [22, 20, 18, 16, 14, 12], "distance from the Sun (AU)",
                    "W1 magnitude (brighter upward)", centre=(.35,.4), height=4.2)
        title = layout.label("Infrared scenarios, not full completeness", font_size=22,
                             color=T.FG).move_to([0,2.85,0])
        reflected = plot.curve(c["distance_au"], c["w1_reflected_10me"], T.ORANGE)
        luminous = plot.curve(c["distance_au"], c["w1_luminous"], T.BLUE)
        limit = plot.hline(depth,T.PURPLE)
        limit_label = layout.label(f"paper input: W1 = {depth:.1f}", font_size=17,
                                   color=T.PURPLE).move_to(plot.p(850,15.0))
        lum_label = layout.label("paper's luminous scenario", font_size=18,
                                 color=T.BLUE).move_to(plot.p(390,13.1))
        refl_label = layout.label("reflected-light model", font_size=18,
                                  color=T.ORANGE).next_to(plot.p(170,22),RIGHT,buff=.1)
        self.play(FadeIn(plot), FadeIn(title), Create(reflected), Create(luminous),
                  FadeIn(limit), FadeIn(limit_label), FadeIn(lum_label),
                  FadeIn(refl_label), run_time=1.2)
        cap = layout.say(self, "The assumed atmosphere changes how far an infrared search can reach.")
        marks = VGroup()
        for x, direction in [(d["reach_reflected_10me_au"],UP+RIGHT),
                             (d["reach_luminous_au"],DOWN)]:
            point = Dot(plot.p(x,depth),radius=.08,color=T.GREEN)
            label = layout.label(f"{x:.0f} AU",font_size=18,color=T.GREEN)
            label.next_to(point,direction,buff=.15)
            marks.add(point,label)
        self.play(FadeIn(marks),run_time=.7)
        cap = layout.say(self, "These curves use a uniform depth and omit the full recovery pipeline.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self, "Sky coverage alone does not determine what WISE could detect.")
