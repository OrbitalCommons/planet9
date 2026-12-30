"""Kaib et al. (2019) -- OSSOS XV: probing the distant solar system with
observed scattering TNOs.

Scattering objects graze Neptune at perihelion and get kicked around in
semi-major axis; lift the perihelion a few AU and they detach, frozen out of
Neptune's reach. A distant planet does the lifting, so the objects still
scattering today constrain it. The paper does this with N-body runs and the
inclinations of 69 OSSOS objects; the crate reproduces the perihelion side of
the argument: the scattering/detached divide from resonance overlap and the
secular lift a revised Planet Nine gives a synthetic scattering population
(anim.json -> papers -> p9-2019-ossos-scattering).
"""
from manim import (
    DOWN,
    LEFT,
    UP,
    Arrow,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    LaggedStart,
    Polygon,
    Rectangle,
    Scene,
    Transform,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, paper, stage, timing, widgets

CRATE = "p9-2019-ossos-scattering"


class OssosScattering2019(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        objs = d["objects"]
        bnd = d["boundary"]
        p9 = d["p9"]
        n_obj = d["n_objects"]

        self.add(paper.scene_header(CRATE))

        # 1. the divide between scattering and detached orbits
        q_top = 200
        ax, labels = stage.plot_axes(
            [0, 1000, 100], [0, q_top, 40], 10.4, 4.5, (0.4, 0.55, 0),
            [(a, f"{a}") for a in range(200, 1001, 200)],
            [(q, f"{q}") for q in range(40, q_top + 1, 40)],
            xlabel="semi-major axis (AU)", ylabel="perihelion distance (AU)")
        pts = [(b["a"], b["q_crit"]) for b in bnd if b["q_crit"] > 0]
        edge = widgets.curve(ax, [a for a, _ in pts], [q for _, q in pts], color=P.ORANGE)
        below = Polygon(ax.c2p(pts[0][0], 0), *[ax.c2p(a, q) for a, q in pts],
                        ax.c2p(pts[-1][0], 0), stroke_width=0)
        below.set_fill(P.ORANGE, opacity=0.12)
        a_nep = dataio.body("Neptune")["a_au"]
        nep = DashedLine(ax.c2p(0, a_nep), ax.c2p(1000, a_nep), color=P.MUTED, stroke_width=1.6)
        nep_lab = layout.label(f"Neptune, {a_nep:.0f} AU", font_size=17, color=P.FG)
        nep_lab.next_to(ax.c2p(20, a_nep), DOWN, buff=0.08, aligned_edge=LEFT)
        pub = DashedLine(ax.c2p(0, d["published_q_boundary"]),
                         ax.c2p(1000, d["published_q_boundary"]), color=P.FG, stroke_width=1.2)
        pub.set_stroke(opacity=0.5)
        pub_lab = layout.label(f"paper: detach near q ≈ {d['published_q_boundary']:.0f} AU",
                               font_size=17, color=P.FG)
        pub_lab.next_to(ax.c2p(20, d["published_q_boundary"]), UP, buff=0.06,
                        aligned_edge=LEFT)
        scat_lab = layout.label("scattering: Neptune kicks the orbit around", font_size=18,
                                color=P.ORANGE)
        scat_lab.move_to(ax.c2p(740, 16))
        det_lab = layout.label("detached: out of Neptune's reach", font_size=18, color=P.FG)
        det_lab.move_to(ax.c2p(300, 140))
        dots = VGroup(*[Dot(ax.c2p(o["a"], o["q"]), radius=0.05, color=P.FG) for o in objs])
        self.play(Create(ax), FadeIn(labels), Create(nep), FadeIn(nep_lab), run_time=1.0)
        cap = layout.say(self, "Neptune can grab an orbit only if its perihelion comes close "
                               "enough", hold=False)
        self.play(Create(edge), FadeIn(below), FadeIn(scat_lab), FadeIn(det_lab), run_time=1.4)
        self.play(Create(pub), FadeIn(pub_lab), run_time=0.8)
        timing.hold_to_read(self, cap, settle=0.2)
        cap = layout.say(self, f"{n_obj} synthetic scattering objects, all just inside the divide",
                         cap, hold=False)
        self.play(FadeIn(dots, lag_ratio=0.03), run_time=1.4)
        timing.hold_to_read(self, cap, settle=0.2)

        # 2. add a distant planet: perihelia are lifted
        lifted = VGroup(*[
            Dot(ax.c2p(o["a"], min(o["q_lifted"], q_top)), radius=0.05,
                color=P.BLUE if o["detached"] else P.FG) for o in objs])
        trails = VGroup(*[
            Arrow(ax.c2p(o["a"], o["q"]), ax.c2p(o["a"], min(o["q_lifted"], q_top)), buff=0.04,
                  color=P.BLUE, stroke_width=1.6, max_tip_length_to_length_ratio=0.08)
            .set_opacity(0.45) for o in objs])
        n_det = sum(1 for o in objs if o["detached"])
        tag = VGroup(
            layout.label(f"with a {p9['mass']:.0f} Earth-mass planet at {p9['a']:.0f} AU",
                         font_size=19, color=P.BLUE),
            layout.label(f"after {d['sculpting_myr']:.0f} million years:  {n_det} of "
                         f"{len(objs)} detached", font_size=19, color=P.BLUE, weight="BOLD"),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        tag.move_to(ax.c2p(30, 190), aligned_edge=LEFT + UP)
        self.play(FadeOut(det_lab), FadeIn(tag[0]), run_time=0.5)
        cap = layout.say(self, "The planet's slow tug lifts their perihelia out of "
                               "Neptune's reach", cap, hold=False)
        self.play(Transform(dots, lifted), LaggedStart(*[Create(t) for t in trails],
                                                      lag_ratio=0.02), run_time=3.0)
        self.play(FadeIn(tag[1]))
        timing.hold_to_read(self, cap, tag, settle=0.4)

        # 3. how that depends on the planet's mass
        sweep = d["sweep"]
        bx0, bw, gap = -4.9, 1.3, 0.72
        base = -1.6
        h = 3.6
        axis = VGroup(
            DashedLine([bx0 - 0.4, base + h, 0], [bx0 + 4 * (bw + gap), base + h, 0],
                       color=P.MUTED, stroke_width=1.2),
            layout.label("all of them", font_size=17, color=P.FG)
            .next_to([bx0 - 0.4, base + h, 0], LEFT, buff=0.1),
            DashedLine([bx0 - 0.4, base, 0], [bx0 + 4 * (bw + gap), base, 0], color=P.MUTED,
                       stroke_width=1.2),
            layout.label("none", font_size=17, color=P.FG)
            .next_to([bx0 - 0.4, base, 0], LEFT, buff=0.1),
        )
        bars, texts, lifts = VGroup(), VGroup(), VGroup()
        for k, s in enumerate(sweep):
            x = bx0 + k * (bw + gap) + bw / 2
            hh = max(h * s["detached"], 0.02)
            r = Rectangle(width=bw, height=hh, stroke_width=0)
            r.set_fill(P.BLUE, opacity=0.75).move_to([x, base + hh / 2, 0])
            bars.add(r)
            unit = "Earth mass" if s["mass"] == 1 else "Earth masses"
            texts.add(layout.label(f"{s['mass']:g} {unit}", font_size=17, color=P.FG)
                      .move_to([x, base - 0.3, 0]))
            texts.add(layout.label(f"{100 * s['detached']:.0f}%", font_size=19, color=P.BLUE,
                                   weight="BOLD").next_to(r, UP, buff=0.1))
            lifts.add(layout.label(f"lift {s['mean_lift_au']:.0f} AU", font_size=17, color=P.FG)
                      .move_to([x, base + 0.35, 0]))
        side = VGroup(
            layout.label("share detached", font_size=18, color=P.FG),
            layout.label(f"within {d['sculpting_myr']:.0f} Myr", font_size=18, color=P.FG),
            layout.label(f"planet: a = {p9['a']:.0f} AU, e = {p9['e']:.2f}", font_size=17,
                         color=P.FG),
            layout.label("in the bars: mean lift", font_size=17, color=P.FG),
        ).arrange(DOWN, buff=0.1, aligned_edge=LEFT)
        side.move_to([bx0 + 4 * (bw + gap) + 0.3, base + h - 0.3, 0], aligned_edge=LEFT + UP)
        plot1 = VGroup(ax, labels, edge, below, nep, nep_lab, pub, pub_lab, scat_lab, dots,
                       trails, tag)
        self.play(FadeOut(plot1), FadeIn(axis), FadeIn(side), run_time=0.8)
        lo = sweep[0]
        cap = layout.say(self, f"Even {lo['mass']:g} Earth mass detaches "
                               f"{100 * lo['detached']:.0f}% of them in "
                               f"{d['sculpting_myr']:.0f} Myr", cap, hold=False)
        self.play(LaggedStart(*[FadeIn(b, shift=UP * 0.2) for b in bars], lag_ratio=0.2),
                  FadeIn(texts, lag_ratio=0.1), run_time=1.6)
        timing.hold_to_read(self, cap, settle=0.2)
        k1 = round(sweep[0]["detached"] * n_obj)
        k2 = round(sweep[1]["detached"] * n_obj)
        cap = layout.say(self, f"The lift grows with mass; {k1} versus {k2} of {n_obj} "
                               f"is small-number scatter", cap, hold=False)
        self.play(LaggedStart(*[FadeIn(t) for t in lifts], lag_ratio=0.2), run_time=1.2)
        timing.hold_to_read(self, cap, settle=0.4)
        self.play(FadeOut(cap), run_time=0.3)

        layout.show_takeaway(
            self, "Objects still scattering today limit how hard a distant planet can pull.",
            settle=1.5)
