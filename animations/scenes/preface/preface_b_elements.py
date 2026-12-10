"""Preface B -- Orienting an orbit, and the geography of the outer system.

Scenes: P03Elements, P04Geography.

Every orbit and number on screen comes from
``anim.json -> preface -> b_elements`` (crates/p9-anim-data/src/preface/b_elements.rs).
"""
import numpy as np
from manim import (
    Annulus,
    Arrow,
    Axes,
    Circle,
    Create,
    DashedLine,
    DashedVMobject,
    Dot,
    DOWN,
    FadeIn,
    FadeOut,
    GrowArrow,
    LEFT,
    Line,
    Polygon,
    RIGHT,
    Scene,
    UP,
    ValueTracker,
    VGroup,
    always_redraw,
    rate_functions,
)

import p9_manim as P
from p9_manim import dataio, layout, orbits, timing
from p9_manim.stage import panel, poly


def _data():
    return dataio.section("preface")["b_elements"]


# ---- a hand-rolled oblique view of 3-D orbit geometry -------------------------

AZ = np.deg2rad(-28.0)


def _rot_z(t):
    c, s = np.cos(t), np.sin(t)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def _rot_x(t):
    c, s = np.cos(t), np.sin(t)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])


class _View:
    """Projects ecliptic-frame 3-D points onto the screen for a camera at
    elevation ``elev`` above the ecliptic (90 deg = looking straight down)."""

    def __init__(self, origin, elev):
        self.o = np.asarray(origin, dtype=float)
        self.elev = elev

    def p(self, v):
        x, y, z = v
        xr = x * np.cos(AZ) - y * np.sin(AZ)
        yr = x * np.sin(AZ) + y * np.cos(AZ)
        return self.o + np.array([xr, yr * np.sin(self.elev) + z * np.cos(self.elev), 0.0])


def _frame(i, node, argp):
    """Rotation taking orbit-plane (perihelion along +x) coordinates to the ecliptic."""
    return _rot_z(node) @ _rot_x(i) @ _rot_z(argp)


def _orbit_xyz(a, e, i, node, argp, n=240):
    E = np.linspace(0.0, 2 * np.pi, n + 1)
    pf = np.stack([a * (np.cos(E) - e), a * np.sqrt(1 - e * e) * np.sin(E), 0.0 * E], axis=1)
    return pf @ _frame(i, node, argp).T


def _split_by_plane(view, xyz, color, width=3.0):
    """Orbit drawn solid above the ecliptic, faint below it."""
    above, below = VGroup(), VGroup()
    run, sign = [xyz[0]], xyz[0][2] >= -1e-9
    for v in xyz[1:]:
        s = v[2] >= -1e-9
        run.append(v)
        if s != sign:
            (above if sign else below).add(poly([view.p(u) for u in run], color, width,
                                                1.0 if sign else 0.3))
            run, sign = [v], s
    (above if sign else below).add(poly([view.p(u) for u in run], color, width,
                                        1.0 if sign else 0.3))
    below.set_z_index(0)
    above.set_z_index(3)
    return VGroup(below, above)


def _arc_xyz(frame, r, t0, t1, n=60):
    t = np.linspace(t0, t1, n)
    return (np.stack([r * np.cos(t), r * np.sin(t), 0.0 * t], axis=1)) @ frame.T


class P03Elements(Scene):
    """Goal: six numbers pin an orbit in space -- a, e for its shape; i, the
    node and the argument of perihelion for its orientation; the longitude of
    perihelion is the combination that says which way it points."""

    def construct(self):
        self.add(layout.scene_title("PREFACE 03", "Six numbers place an orbit in space"))
        d = _data()["demo"]
        R = 2.75                              # ecliptic disk radius (scene units)
        k = 3.3 / d["big_q"]                  # scene units per AU
        a, e = d["a"] * k, d["e"]
        I = ValueTracker(0.0)
        NODE = ValueTracker(0.0)
        ARGP = ValueTracker(0.0)
        ELEV = ValueTracker(np.deg2rad(30.0))
        origin = np.array([-2.0, -0.05, 0.0])

        def view():
            return _View(origin, ELEV.get_value())

        def disk():
            v = view()
            ring = [v.p((R * np.cos(t), R * np.sin(t), 0.0)) for t in np.linspace(0, 2 * np.pi, 120)]
            g = Polygon(*ring, stroke_color=P.MUTED, stroke_width=1.5)
            return g.set_fill(P.MUTED, opacity=0.16).set_z_index(1)

        def ref_arrow():
            v = view()
            return Arrow(v.p((0, 0, 0)), v.p((R + 0.35, 0, 0)), buff=0, color=P.FG,
                         stroke_width=2.5, tip_length=0.18).set_z_index(2)

        def ref_label():
            v = view()
            return layout.label("reference\ndirection", font_size=17, color=P.FG).next_to(
                v.p((R + 0.35, 0, 0)), RIGHT, buff=0.1)

        def frame():
            return _frame(I.get_value(), NODE.get_value(), ARGP.get_value())

        def orbit():
            xyz = _orbit_xyz(a, e, I.get_value(), NODE.get_value(), ARGP.get_value())
            return _split_by_plane(view(), xyz, P.GREEN)

        def peri():
            v = view()
            tip = frame() @ np.array([a * (1 - e), 0.0, 0.0])
            return VGroup(Line(v.p((0, 0, 0)), v.p(tip), color=P.ORANGE, stroke_width=3),
                          Dot(v.p(tip), radius=0.07, color=P.ORANGE)).set_z_index(4)

        sun = always_redraw(lambda: orbits.sun(radius=0.1).move_to(view().p((0, 0, 0))).set_z_index(5))
        plane = always_redraw(disk)
        ref = always_redraw(ref_arrow)
        ref_lbl = always_redraw(ref_label)
        orb = always_redraw(orbit)
        apse = always_redraw(peri)

        # the ecliptic label sits off the disk, bottom-left, where the tilted
        # orbit never reaches, with a leader to the disk's rim
        ecl_lbl = layout.label("ecliptic: the planets' plane", font_size=18, color=P.FG)
        ecl_lbl.move_to(np.array([-6.6, -2.0, 0.0]), aligned_edge=LEFT)
        rim = view().p((R * np.cos(np.deg2rad(215)), R * np.sin(np.deg2rad(215)), 0.0))
        ecl_ptr = Line(ecl_lbl.get_top() + UP * 0.05, rim, color=P.FG, stroke_width=1.2, buff=0.05)
        ecl = VGroup(ecl_lbl, ecl_ptr)
        cap = layout.say(self, f"Six numbers pin down any orbit. Here is a real one: {d['name']}.",
                         hold=False)
        self.play(FadeIn(plane), FadeIn(sun), FadeIn(ref), FadeIn(ref_lbl))
        self.play(FadeIn(ecl), Create(orb), FadeIn(apse))

        def rows():
            deg = np.rad2deg
            return panel([
                (f"{d['name']}", P.GREEN),
                (f"a = {d['a']:.0f} AU      size", P.FG),
                (f"e = {d['e']:.2f}          stretch", P.FG),
                (f"i = {deg(I.get_value()):.1f}°   tilt", P.TEAL),
                (f"Ω = {deg(NODE.get_value()):.1f}°   node", P.PURPLE),
                (f"ω = {deg(ARGP.get_value()):.1f}°   perihelion", P.ORANGE),
            ], anchor=np.array([2.6, 2.75, 0.0]), font_size=21, buff=0.24)

        table = always_redraw(rows)
        self.play(FadeIn(table))
        timing.hold_to_read(self, cap, settle=0.0)

        # --- tilt: i ---
        def node_dir():
            n = NODE.get_value()
            return np.array([np.cos(n), np.sin(n), 0.0])

        def node_line():
            v = view()
            nd = node_dir()
            return DashedLine(v.p(-R * nd), v.p(R * nd), color=P.PURPLE, stroke_width=2,
                              dash_length=0.1).set_z_index(2)

        def asc_node():
            # where the orbit climbs through the ecliptic: true anomaly = -omega
            v = view()
            nu = -ARGP.get_value()
            r = a * (1 - e * e) / (1 + e * np.cos(nu))
            p = v.p(r * node_dir())
            lbl = layout.label("node", font_size=18, color=P.PURPLE)
            out = v.p(node_dir()) - v.p((0, 0, 0))
            out = out / max(np.linalg.norm(out), 1e-6)
            # stepped off the hinge beside the node: clockwise in the side view
            # (the tilt label i sits counter-clockwise), turning to counter-
            # clockwise as the camera rises (clear of the ω arc seen from above)
            side_view = float(np.clip(np.cos(ELEV.get_value()) / np.cos(np.deg2rad(30.0)), 0.0, 1.0))
            th = np.pi / 2 * (1.0 - 2.0 * side_view)
            side = np.array([out[0] * np.cos(th) - out[1] * np.sin(th),
                             out[0] * np.sin(th) + out[1] * np.cos(th), 0.0])
            clear = abs(side[0]) * lbl.width / 2 + abs(side[1]) * lbl.height / 2 + 0.12
            lbl.move_to(p + 0.35 * (1.0 - side_view) * out + clear * side)
            return VGroup(Dot(p, radius=0.07, color=P.PURPLE), lbl).set_z_index(6)

        def tilt_arc():
            v = view()
            n = node_dir()
            perp = np.cross([0, 0, 1.0], n)
            i = I.get_value()
            c = a * (1 - e * e) / (1 + e * np.cos(-ARGP.get_value())) * n
            pts = [v.p(c + 0.55 * (np.cos(t) * perp + np.sin(t) * np.array([0, 0, 1.0])))
                   for t in np.linspace(0, i, 20)]
            g = VGroup(poly(pts, P.TEAL, 3))
            g.add(layout.label("i", font_size=22, color=P.TEAL).move_to(
                v.p(c + 0.85 * (np.cos(i / 2) * perp + np.sin(i / 2) * np.array([0, 0, 1.0])))))
            # a tilt angle is only readable from the side: fade it as the camera rises
            fade = float(np.clip(np.cos(ELEV.get_value()) / np.cos(np.deg2rad(30.0)), 0.0, 1.0))
            g[0].set_stroke(opacity=fade)
            g[1].set_opacity(fade)
            return g.set_z_index(6)

        nline = always_redraw(node_line)
        anode = always_redraw(asc_node)
        iarc = always_redraw(tilt_arc)
        cap = layout.say(self, "i: tip the orbit's plane out of the ecliptic, about a hinge.", cap,
                         hold=False)
        self.add(nline, anode, iarc)
        self.play(I.animate.set_value(np.deg2rad(d["i_deg"])), run_time=timing.reading_time(cap) + 0.5)

        # --- node: Omega ---
        def node_arc():
            v = view()
            n = NODE.get_value()
            pts = [v.p(p) for p in _arc_xyz(np.eye(3), 1.3, 0.0, n)]
            g = VGroup(poly(pts, P.PURPLE, 3))
            g.add(layout.label("Ω", font_size=22, color=P.PURPLE).move_to(
                v.p((1.6 * np.cos(n / 2), 1.6 * np.sin(n / 2), 0.0))))
            return g.set_z_index(6)

        narc = always_redraw(node_arc)
        self.add(narc)
        cap = layout.say(self, "Ω: swing the hinge round, measured from the reference direction.", cap,
                         hold=False)
        self.play(NODE.animate.set_value(np.deg2rad(d["node_deg"])),
                  run_time=timing.reading_time(cap) + 0.5)

        # --- argument of perihelion: omega ---
        def argp_arc():
            v = view()
            fr = _rot_z(NODE.get_value()) @ _rot_x(I.get_value())
            w = ARGP.get_value()
            pts = [v.p(p) for p in _arc_xyz(fr, 0.8, 0.0, w)]
            g = VGroup(poly(pts, P.ORANGE, 3))
            mid = _arc_xyz(fr, 1.05, w / 2, w / 2, n=1)[0]
            g.add(layout.label("ω", font_size=22, color=P.ORANGE).move_to(v.p(mid)))
            return g.set_z_index(6)

        warc = always_redraw(argp_arc)
        self.add(warc)
        cap = layout.say(self, "ω: slide perihelion round within the tilted plane, from the node.", cap,
                         hold=False)
        self.play(ARGP.animate.set_value(np.deg2rad(d["argp_deg"])),
                  run_time=timing.reading_time(cap) + 0.8)

        # --- look down from above: longitude of perihelion ---
        cap = layout.say(self, "Now look straight down on the planets' plane.", cap, hold=False)
        self.play(FadeOut(ecl), ELEV.animate.set_value(np.pi / 2), run_time=3.0,
                  rate_func=rate_functions.smooth)
        vp = np.deg2rad(d["varpi_deg"])
        top = view()
        varpi_arc = poly([top.p((2.1 * np.cos(t), 2.1 * np.sin(t), 0.0))
                          for t in np.linspace(0.0, vp, 40)], P.FG, 4).set_z_index(7)
        varpi_lbl = layout.label("ϖ", font_size=26, color=P.FG, weight="BOLD").move_to(
            top.p((2.45 * np.cos(vp / 2), 2.45 * np.sin(vp / 2), 0.0))).set_z_index(7)
        total = d["node_deg"] + d["argp_deg"]
        eq = VGroup(
            layout.equation(r"\varpi = \Omega + \omega", color=P.FG).scale(0.75),
            layout.equation(rf"= {d['node_deg']:.1f}^\circ + {d['argp_deg']:.1f}^\circ"
                            rf" = {total:.1f}^\circ", color=P.FG).scale(0.62),
            layout.equation(rf"\equiv {d['varpi_deg']:.1f}^\circ", color=P.FG).scale(0.62),
        ).arrange(DOWN, buff=0.14, aligned_edge=LEFT)
        eq.next_to(table, DOWN, buff=0.35, aligned_edge=LEFT)
        cap = layout.say(self, "ϖ = Ω + ω, the longitude of perihelion: which way the orbit points.",
                         cap, hold=False)
        self.play(Create(varpi_arc), FadeIn(varpi_lbl), FadeIn(eq))
        timing.hold_to_read(self, cap, settle=0.3)

        # --- the sixth number: where along the orbit the body is ---
        for m in (sun, plane, ref, ref_lbl, orb, apse, nline, anode, iarc, narc, warc, table):
            m.clear_updaters()
        fr = frame()
        lap_s = 5.0                                    # seconds per drawn lap
        M = ValueTracker(0.0)
        M.add_updater(lambda m, dt: m.increment_value(2 * np.pi * dt / lap_s))

        def body():
            nu = orbits.nu_from_mean_anomaly(e, M.get_value() % (2 * np.pi))
            r = a * (1 - e * e) / (1 + e * np.cos(nu))
            return Dot(top.p(fr @ np.array([r * np.cos(nu), r * np.sin(nu), 0.0])), radius=0.09,
                       color=P.GREEN).set_z_index(8)

        dot = always_redraw(body)
        m_row = layout.label(f"M: where it is now\n(one lap: {d['period_yr']:,.0f} yr)",
                             font_size=19, color=P.GREEN)
        m_row.next_to(eq, DOWN, buff=0.3, aligned_edge=LEFT)
        cap = layout.say(self, "The sixth number, M, says where along the orbit the body is.", cap,
                         hold=False)
        self.add(M, dot)
        self.play(FadeIn(m_row))
        timing.hold_to_read(self, cap, settle=0.5)
        cap = layout.say(self, "Planet Nine's evidence lives in ϖ, and in how the planes tilt.", cap,
                         settle=0.3)
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(self, "Shape: a, e.  Plane: i, Ω.  Pointing: ϖ = Ω + ω.  Position: M.",
                             settle=1.5)


# ---- P04 ----------------------------------------------------------------------

def _nice_length(target):
    """The 1-2-5 round number of AU closest (in log) to ``target`` AU."""
    best = None
    for k in range(-1, 5):
        for m in (1, 2, 5):
            v = m * 10 ** k
            if best is None or abs(np.log(v / target)) < abs(np.log(best / target)):
                best = v
    return best


def _light(hours):
    if hours < 1.0:
        return f"{hours * 60:.0f} light-minutes"
    if hours < 48.0:
        return f"{hours:.1f} light-hours"
    return f"{hours / 24:.1f} light-days"


def _window(x, lo, hi, soft=1.35):
    """Opacity ramp: 1 inside [lo, hi], fading to 0 a factor ``soft`` outside."""
    if x <= 0:
        return 0.0
    if x < lo:
        return float(np.clip(np.log(x / (lo / soft)) / np.log(soft), 0, 1))
    if x > hi:
        return float(np.clip(1 - np.log(x / hi) / np.log(soft), 0, 1))
    return 1.0


# the drawable stage (x0, x1, y0, y1): 0.3 in from the frame sides, below the
# header and above the caption zone
STAGE = (-6.8, 6.8, -2.55, 3.05)


def _clip(points, box=STAGE):
    """The runs of a polyline's ``points`` that lie inside ``box``."""
    runs, cur = [], []
    for p in points:
        if box[0] <= p[0] <= box[1] and box[2] <= p[1] <= box[3]:
            cur.append(p)
        else:
            if len(cur) > 1:
                runs.append(cur)
            cur = []
    if len(cur) > 1:
        runs.append(cur)
    return runs


def _room(o, box=STAGE):
    """Radius of the largest circle about ``o`` that stays on the stage."""
    return min(o[0] - box[0], box[1] - o[0], o[1] - box[2], box[3] - o[1])


class P04Geography(Scene):
    """Goal: a to-scale tour of where everything is -- planets, Kuiper belt,
    the distant objects, Planet Nine -- and the (a, q) map that shows the
    distant objects sit out of Neptune's reach."""

    def construct(self):
        self.add(layout.scene_title("PREFACE 04", "The outer solar system, to scale"))
        g = _data()["geography"]
        cap, old = self._zoom(g)
        self._aq_map(g, cap, old)

    def _zoom(self, g):
        LZ = ValueTracker(np.log10(1.0 / 2.0))          # log10(AU per scene unit)
        ref = next(p for p in g["p9"] if p["label"].startswith("Batygin et al. 2019"))
        # the last view fits every distant orbit and Planet Nine's on the stage,
        # left of the side panel
        far = np.array([p[:2] for o in g["distant"] for p in o["xyz"]] + [p[:2] for p in ref["xyz"]])
        (xmin, ymin), (xmax, ymax) = far.min(axis=0), far.max(axis=0)
        s_end = max((ymax - ymin) / 5.4, (xmax - xmin) / 7.6)
        lz_end = np.log10(s_end)
        o0 = np.array([-1.0, 0.0, 0.0])
        o1 = np.array([-2.4 - (xmax + xmin) / 2 / s_end, 0.25 - (ymax + ymin) / 2 / s_end, 0.0])

        def origin():
            f = np.clip((LZ.get_value() - 1.4) / (lz_end - 1.4), 0.0, 1.0)
            return o0 + (o1 - o0) * f

        def to_scene(xy, s, o):
            return [o + np.array([p[0] / s, p[1] / s, 0.0]) for p in xy]

        # label angle per planet, alternating sides so neighbours never collide
        angles = {"Earth": 55, "Jupiter": 55, "Saturn": 125, "Uranus": 55, "Neptune": 125}
        light = g["light_hr_per_au"]
        DIST = ValueTracker(0.0)

        k_lo, k_hi = g["kuiper_belt_au"]
        # the right-hand column (scale bar, then the Planet Nine panel) stays clear
        left_box = (STAGE[0], 2.4, STAGE[2], STAGE[3])

        def world():
            s = 10 ** LZ.get_value()
            o = origin()
            room = _room(o)

            def fit(r):
                # circles fade out before they would reach past the stage edge
                return float(np.clip((room - r) / 0.3, 0.0, 1.0))

            out = VGroup()
            # Kuiper belt
            k_in, k_out = k_lo / s, k_hi / s
            if 0.06 < k_out and fit(k_out) > 0:
                ring = Annulus(inner_radius=k_in, outer_radius=k_out, stroke_width=0,
                               fill_color=P.GREEN, fill_opacity=0.07 * fit(k_out)).move_to(o)
                out.add(ring)
                w = _window(k_out, 1.2, 2.6) * fit(k_out)
                if w > 0:
                    out.add(layout.label(f"Kuiper belt, {k_lo:.0f}-{k_hi:.0f} AU", font_size=18,
                                         color=P.GREEN)
                            .set_opacity(w).next_to(o + RIGHT * k_out, RIGHT, buff=0.15))
            for pl in g["planets"]:
                r = pl["a"] / s
                if 0.04 < r and fit(r) > 0:
                    fade = float(np.clip((r - 0.04) / 0.1, 0, 1)) * fit(r)
                    out.add(Circle(radius=r, color=P.FG, stroke_width=1.8)
                            .move_to(o).set_stroke(opacity=fade))
                    w = _window(r, 0.9, 2.9) * fit(r)
                    if w > 0:
                        t = np.deg2rad(angles[pl["name"]])
                        pos = o + r * np.array([np.cos(t), np.sin(t), 0.0])
                        side = UP + (RIGHT if np.cos(t) > 0 else LEFT)
                        out.add(layout.label(pl["name"], font_size=19).set_opacity(w)
                                .next_to(pos, side, buff=0.05))
            pl = g["pluto"]
            pts = to_scene(pl["xyz"], s, o)
            rmax = max(np.linalg.norm(p - o) for p in pts)
            if 0.05 < rmax and fit(rmax) > 0:
                out.add(poly(pts, P.GREEN, 1.8, 0.9 * fit(rmax)))
                w = _window(rmax, 1.0, 2.8) * fit(rmax)
                if w > 0:
                    out.add(layout.label("Pluto", font_size=18, color=P.GREEN).set_opacity(w)
                            .next_to(o + LEFT * rmax, LEFT, buff=0.1))
            vr = g["voyager1_au"] / s
            if 0.2 < vr and fit(vr) > 0:
                out.add(DashedVMobject(Circle(radius=vr, color=P.PURPLE, stroke_width=1.6)
                                       .move_to(o), num_dashes=60).set_stroke(opacity=fit(vr)))
                w = _window(vr, 0.9, 2.2) * fit(vr)
                if w > 0:
                    out.add(layout.label(f"Voyager 1 today: {g['voyager1_au']:.0f} AU", font_size=18,
                                         color=P.PURPLE).set_opacity(w)
                            .next_to(o + UP * vr, UP, buff=0.08))
            w = DIST.get_value()
            if w > 0.01:
                # distant orbits are clipped to the stage while the view pulls back
                for obj in g["distant"]:
                    for run in _clip(to_scene(obj["xyz"], s, o), left_box):
                        out.add(poly(run, P.GREEN, 1.4, 0.75 * w))
            out.add(orbits.sun(radius=0.08).move_to(o))
            return out

        def scale_bar():
            s = 10 ** LZ.get_value()
            L = _nice_length(1.4 * s)
            left = np.array([3.6, 2.55, 0.0])
            bar = Line(left, left + RIGHT * L / s, color=P.FG, stroke_width=3)
            ends = VGroup(*[Line(p + UP * 0.08, p + DOWN * 0.08, color=P.FG, stroke_width=3)
                            for p in (bar.get_start(), bar.get_end())])
            txt = layout.label(f"{L:g} AU  =  {_light(L * light)}", font_size=18)
            txt.next_to(bar, UP, buff=0.12, aligned_edge=LEFT)
            return VGroup(bar, ends, txt)

        view = always_redraw(world)
        bar = always_redraw(scale_bar)
        self.add(view, bar)
        cap = layout.say(self, "Everything to scale. Earth: 1 AU, the Earth-Sun distance.", settle=0.0)

        stops = [
            (np.log10(g["neptune_a"] / 2.0),
             f"Neptune, the last planet: {g['neptune_a']:.0f} AU, "
             f"{g['light_hr_neptune']:.1f} light-hours from the Sun."),
            (np.log10(k_hi / 2.0),
             f"The Kuiper belt: icy bodies from {k_lo:.0f} to {k_hi:.0f} AU, Pluto among them."),
            (np.log10(g["voyager1_au"] / 1.6),
             f"Voyager 1, our farthest probe: only {g['voyager1_au']:.0f} AU out after "
             f"{g['voyager1_years_flown']:.0f} years."),
            (lz_end, "Beyond: the distant objects, on orbits hundreds of AU long."),
        ]
        for lz, text in stops:
            anims = [LZ.animate.set_value(lz)]
            if lz == lz_end:
                anims.append(DIST.animate.set_value(1.0))
            cap = layout.say(self, text, cap, hold=False)
            self.play(*anims, run_time=2.4, rate_func=rate_functions.smooth)
            timing.hold_to_read(self, cap, settle=0.0, extra=-1.0)

        view.clear_updaters()
        bar.clear_updaters()
        s = 10 ** lz_end
        o = origin()
        p9 = DashedVMobject(poly([o + np.array([p[0] / s, p[1] / s, 0.0]) for p in ref["xyz"]],
                                 P.BLUE, 3.2), num_dashes=80).set_z_index(4)
        p9_lbl = layout.label("Planet Nine?", font_size=20, color=P.BLUE, weight="BOLD")
        rightmost = max(p9.get_all_points(), key=lambda q: q[0])
        p9_lbl.next_to(rightmost, RIGHT, buff=0.2)
        facts = panel([
            ("sunlight takes", P.FG),
            (f"to Neptune:  {g['light_hr_neptune']:.1f} hours", P.FG),
            (f"to Planet Nine:  {g['light_day_p9']:.1f} days", P.BLUE),
            ("sunlight there is", P.FG),
            (f"1/{1 / g['sunlight_p9_vs_neptune']:.0f} as bright as at Neptune", P.BLUE),
            (f"Voyager 1 would need {g['voyager1_yr_to_p9']:.0f} yr", P.PURPLE),
        ], anchor=np.array([2.7, 2.3, 0.0]), font_size=20, buff=0.2)
        cap = layout.say(self, f"Planet Nine's proposed orbit: a = {ref['a']:.0f} AU.", cap, hold=False)
        self.play(Create(p9), FadeIn(p9_lbl), run_time=2.0)
        self.play(FadeIn(facts, shift=LEFT * 0.1))
        timing.hold_to_read(self, facts, settle=0.2)
        return cap, VGroup(view, bar, p9, p9_lbl, facts)

    def _aq_map(self, g, cap, old):
        # log10(a) in [2, 3.5] and q in [25, 85] AU, offset so the axes meet bottom-left
        ax = Axes(x_range=[0, 1.5, 0.5], y_range=[0, 60, 10], x_length=8.2, y_length=4.0,
                  axis_config={"color": P.MUTED, "include_tip": False})
        ax.move_to(np.array([-1.3, 0.35, 0.0]))

        def c2p(a_au, q_au):
            return ax.c2p(np.log10(a_au) - 2.0, q_au - 25.0)

        ticks = VGroup()
        for a_t in (100, 200, 500, 1000, 2000):
            ticks.add(layout.label(f"{a_t:,}", font_size=17).next_to(c2p(a_t, 25), DOWN, buff=0.12))
        for q_t in range(30, 86, 10):
            ticks.add(layout.label(str(q_t), font_size=17).next_to(c2p(100, q_t), LEFT, buff=0.12))
        xl = layout.label("orbit size a (AU)", font_size=19).next_to(ticks, DOWN, buff=0.15)
        xl.set_x(ax.get_center()[0])
        yl = layout.label("closest approach q (AU)", font_size=19).rotate(np.pi / 2)
        yl.next_to(ax, LEFT, buff=0.55)

        qn = g["neptune_a"]
        qd = g["detached_q_min"]
        reach = Polygon(c2p(100, 25), c2p(3162, 25), c2p(3162, qd), c2p(100, qd),
                        stroke_width=0).set_fill(P.ORANGE, opacity=0.14)
        nep = DashedLine(c2p(100, qn), c2p(3162, qn), color=P.FG, stroke_width=1.8)
        strip = (25.0 + qn) / 2
        nep_lbl = layout.label("Neptune's orbit", font_size=17).move_to(c2p(1800, strip))
        reach_lbl = layout.label(f"q < {qd:.0f} AU: Neptune still tugs on these", font_size=17,
                                 color=P.ORANGE).move_to(c2p(300, strip))
        # upper right of the plot, clear of the q ticks and the named objects
        det_lbl = layout.label("detached: out of Neptune's reach", font_size=18, color=P.GREEN)
        det_lbl.move_to(c2p(700, 83), aligned_edge=LEFT)

        cap = layout.say(self, "A map of the distant objects: orbit size against closest approach.",
                         cap, hold=False)
        dots = VGroup(*[Dot(c2p(o["a"], o["q"]), radius=0.065, color=P.GREEN) for o in g["aq"]])
        self.play(FadeOut(old), run_time=0.5)
        self.play(Create(ax), FadeIn(ticks), FadeIn(xl), FadeIn(yl), FadeIn(reach), Create(nep),
                  FadeIn(nep_lbl), FadeIn(reach_lbl), run_time=1.2)
        self.play(FadeIn(dots, lag_ratio=0.08), run_time=1.6)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.0)

        named = {"Sedna": RIGHT, "2012 VP113": RIGHT, "2015 TG387": UP,
                 "Ammonite (2023 KQ14)": LEFT}
        tags = VGroup()
        for o in g["aq"]:
            if o["name"] in named:
                name = "Ammonite" if o["name"].startswith("Ammonite") else o["name"]
                tags.add(layout.label(name, font_size=17, color=P.GREEN)
                         .next_to(c2p(o["a"], o["q"]), named[o["name"]], buff=0.1))
        cap = layout.say(self, "Many never come near Neptune. Neptune alone cannot have put them there.",
                         cap, hold=False)
        self.play(FadeIn(det_lbl), FadeIn(tags))
        timing.hold_to_read(self, cap, settle=0.2)

        q9 = min(p["q"] for p in g["p9"])
        q9_hi = max(p["q"] for p in g["p9"])
        ref_a = next(p["a"] for p in g["p9"] if p["label"].startswith("Batygin et al. 2019"))
        base = c2p(ref_a, 85) + UP * 0.1
        up = Arrow(base, base + UP * 0.6, buff=0, color=P.BLUE, stroke_width=5, tip_length=0.2)
        up_lbl = layout.label(f"Planet Nine (a = {ref_a:.0f} AU): q = {q9:.0f}-{q9_hi:.0f} AU, off the top",
                              font_size=18, color=P.BLUE)
        up_lbl.next_to(up, RIGHT, buff=0.15)
        cap = layout.say(self, "Something beyond them could have lifted and shaped these orbits.", cap,
                         hold=False)
        self.play(GrowArrow(up), FadeIn(up_lbl))
        timing.hold_to_read(self, cap, settle=0.3)
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(self, "Past Neptune lie orbits hundreds of AU long: Planet Nine's realm.",
                             settle=1.5)
