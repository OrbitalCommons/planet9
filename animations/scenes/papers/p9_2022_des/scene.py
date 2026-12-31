"""Real DES exposure recovery; the earlier published ZTF outcome is a prior."""
from manim import Scene, VGroup, FadeIn, FadeOut, Create, Polygon, DOWN, RIGHT, UP
from p9_manim import dataio, layout, paper, sky, theme as T
from p9_manim.plot import Plot

CRATE = "p9-2022-des"


class Des2022(Scene):
    def construct(self):
        d = dataio.paper(CRATE)
        self.add(paper.scene_header(CRATE))
        m = sky.SkyMap(width=9.4, dec_range=(-80,80), centre=(-1.3,.5,0), ra_centre=0)
        ecl, gal = m.reference_curves()
        fields = m.dots(d["pointings"], color=T.PURPLE, radius=.035)
        prior = m.dots([p for p in d["population"] if p["published_ztf"]], color=T.RED, radius=.025)
        new = m.dots([p for p in d["population"] if not p["published_ztf"] and p["recovered_des"]], color=T.GREEN, radius=.04)
        rest = m.dots([p for p in d["population"] if not p["published_ztf"] and not p["recovered_des"]], color=T.TEAL, radius=.025)
        key = VGroup(
            layout.label("sampled fields",font_size=17,color=T.PURPLE),
            layout.label("published ZTF",font_size=17,color=T.RED),
            layout.label("new DES recovery",font_size=17,color=T.GREEN),
            layout.label("still possible",font_size=17,color=T.TEAL),
        ).arrange(DOWN,buff=.22)
        key.next_to(m.frame,RIGHT,buff=.25).align_to(m.frame,UP)
        self.play(FadeIn(m),Create(ecl),Create(gal),FadeIn(fields),FadeIn(key),run_time=1)
        self.play(FadeIn(prior),FadeIn(rest),run_time=.7)
        cap=layout.say(self,"The earlier ZTF result is an input to this DES test.")
        self.play(FadeIn(new),run_time=.6)
        cap=layout.say(self,f"We test the published orbits against {d['n_exposures']:,} real exposures.",cap)
        cap=layout.say(self,"Actual dates and detection efficiencies replace a calibrated recovery factor.",cap)
        self.play(FadeOut(VGroup(m,ecl,gal,fields,key,prior,new,rest,cap)),run_time=.5)

        h=d["histogram"]
        plot=Plot([h["g_edges"][0],h["g_edges"][-1]],[0,h["top"]],h["g_edges"][2:-1:4],h["y_ticks"],
                  "g magnitude (fainter to the right)","synthetic planets",
                  width=8.2,height=4.2,centre=(-1.35,.5))
        bars=VGroup()
        des_bars=VGroup()
        for i in range(len(h["ztf"])):
            base=0
            for counts,color in [(h["ztf"],T.RED),(h["des"],T.GREEN),(h["remaining"],T.TEAL)]:
                value=counts[i]
                if value:
                    a=plot.p(h["g_edges"][i],base);b=plot.p(h["g_edges"][i+1],base+value)
                    initial=T.TEAL if color==T.GREEN else color
                    bar=Polygon(a,[b[0],a[1],0],b,[a[0],b[1],0],stroke_width=.3,color=initial).set_fill(initial,opacity=.7)
                    bars.add(bar)
                    if color==T.GREEN:
                        des_bars.add(bar)
                base+=value
        readout=VGroup(
            layout.label("field-crossing recovery",font_size=17,color=T.FG),
            layout.label(f"{100*d['recovery']:.2f}%",font_size=28,color=T.PURPLE),
            layout.label(f"paper: {100*d['published_recovery']:.1f}%",font_size=17,color=T.SUBTLE),
            layout.label("additional exclusion",font_size=17,color=T.FG),
            layout.label(f"{100*d['des_unique']:.3f}%",font_size=28,color=T.GREEN),
            layout.label(f"paper: {100*d['published_des_unique']:.3f}%",font_size=17,color=T.SUBTLE),
        ).arrange(DOWN,buff=.18)
        readout.next_to(plot.p(h["g_edges"][-1],h["top"]),RIGHT,buff=.35).align_to(plot.p(h["g_edges"][-1],h["top"]),UP)
        legend=VGroup(*[layout.label(s,font_size=17,color=c) for s,c in [("published ZTF",T.RED),("new DES",T.GREEN),("remaining",T.TEAL)]]).arrange(RIGHT,buff=.4)
        legend.move_to([-1.3,2.95,0])
        self.play(FadeIn(plot),FadeIn(bars),FadeIn(legend[0]),FadeIn(legend[2]),run_time=1.2)
        cap=layout.say(self,"Most predicted planets never cross a DES field.")
        self.play(FadeIn(readout[:3]),run_time=.6)
        cap=layout.say(self,"Recovery needs repeated sightings across multiple observing seasons.",cap)
        self.play(*[bar.animate.set_fill(T.GREEN,opacity=.7).set_stroke(T.GREEN) for bar in des_bars],
                  FadeIn(legend[1]),FadeIn(readout[3:]),run_time=.8)
        cap=layout.say(self,"The code applies a stricter test to groups of three sightings.",cap)
        cap=layout.say(self,"CCD shapes are averaged, and the original random seed is unavailable.",cap)
        self.play(FadeOut(cap),run_time=.3)
        layout.show_takeaway(self,f"DES adds {100*d['des_unique']:.2f}% beyond the published ZTF search.")
