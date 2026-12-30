"""The YouTube thumbnail: one still, not part of the film.

Render (from animations/):
    PYTHONPATH=. manim render -s -r 1280,720 --format png scenes/frame/thumbnail.py Thumbnail

The map is the opening hook's: the ten aligned distant orbits from Brown
(2017), Neptune's orbit, and the planet's dashed orbit pointing the other way.
"""
import numpy as np
from manim import DOWN, LEFT, Circle, DashedVMobject, Dot, Scene, Text, VGroup

import p9_manim as P
from p9_manim import ledger, orbits
from p9_manim.stage import poly
from scenes.preface.preface_a_foundations import _data, _pointers, _pts


class Thumbnail(Scene):
    def construct(self):
        d = _data()["hook"]
        etnos, p9 = d["etnos"], d["p9"]
        allx = [p[0] for o in etnos for p in o["xyz"]] + [p[0] for p in p9["xyz"]]
        ally = [p[1] for o in etnos for p in o["xyz"]] + [p[1] for p in p9["xyz"]]
        s = 6.4 / (max(ally) - min(ally))
        origin = np.array([-3.6 - s * (max(allx) + min(allx)) / 2,
                           -0.25 - s * (max(ally) + min(ally)) / 2, 0.0])

        swarm = VGroup(*[poly(_pts(o["xyz"], s, origin), P.GREEN, width=3.0, opacity=0.75)
                         for o in etnos])
        arrows = _pointers([o["varpi_deg"] for o in etnos], origin, P.GREEN, length=1.4, width=4)
        nep = Circle(radius=d["neptune_a"] * s, color=P.FG, stroke_width=2.5).move_to(origin)
        p9_pts = _pts(p9["xyz"], s, origin)
        p9_orbit = DashedVMobject(poly(p9_pts, P.BLUE, width=5.0), num_dashes=60)
        p9_arrow = _pointers([p9["varpi_deg"]], origin, P.BLUE, length=2.2, width=7)
        # the planet itself, near aphelion: the far end of its orbit from the Sun
        far = max(p9_pts, key=lambda p: np.linalg.norm(p - origin))
        planet = VGroup(Dot(far, radius=0.36, color=P.BLUE, fill_opacity=0.18),
                        Dot(far, radius=0.22, color=P.BLUE, fill_opacity=0.35),
                        Dot(far, radius=0.12, color=P.BLUE))
        self.add(swarm, arrows, nep, orbits.sun(radius=0.1).move_to(origin), p9_orbit, p9_arrow,
                 planet)

        title = Text("Planet9", color=P.FG, font_size=120, weight="BOLD")
        lines = VGroup(
            Text(f"{len(ledger.entries())} papers, recomputed", color=P.GREEN, font_size=46,
                 weight="BOLD"),
            Text("Where should a space", color=P.TEAL, font_size=46, weight="BOLD"),
            Text("telescope look?", color=P.TEAL, font_size=46, weight="BOLD"),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.22)
        text = VGroup(title, lines).arrange(DOWN, aligned_edge=LEFT, buff=0.45)
        text.scale_to_fit_width(6.4).move_to(np.array([3.4, 0.0, 0.0]))
        self.add(text)
