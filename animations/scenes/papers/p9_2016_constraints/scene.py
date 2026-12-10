"""Brown & Batygin (2016) -- observational constraints on the orbit and location
of Planet Nine.

Two months after the hypothesis, the follow-up asks two practical questions:
which planets actually reproduce the alignment, and where on the sky could such
a planet still be hiding. The grid of trial planets, the nominal orbit's path
across the sky and its brightness along that path are the crate's own
(anim.json -> papers -> p9-2016-constraints). The crate does not rerun the
paper's 4-Gyr simulations, so it has no per-trial outcome to colour the grid
with; the scene shows the grid only as the mechanism and moves on to the sky,
which it does compute. The published surveyable share comes from the ledger.
"""
from manim import (
    DOWN,
    RIGHT,
    UP,
    Create,
    DashedLine,
    Dot,
    FadeIn,
    FadeOut,
    Indicate,
    LaggedStart,
    Rectangle,
    Scene,
    VGroup,
)

import p9_manim as P
from p9_manim import dataio, layout, ledger, paper, sky, timing, widgets

CRATE = "p9-2016-constraints"


def plated(text, color, font_size=17):
    """A label on a background plate, readable where map curves cross it."""
    lab = layout.label(text, font_size=font_size, color=color)
    box = Rectangle(width=lab.width + 0.12, height=lab.height + 0.12, stroke_width=0)
    box.set_fill("#16171f", opacity=0.9).move_to(lab)
    return VGroup(box, lab)


def readout(label, value, color):
    """``paper.result_readout`` with its label in the foreground colour, so it
    reads at 480p."""
    r = paper.result_readout(label, value, color=color)
    r[1][0].set_color(P.FG)
    return r


class Constraints2016(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]
        grid = d["grid"]
        orbit = d["orbit"]
        depth = d["wide_depth"]
        published = float(ledger.entry(CRATE)["result"]["published"])

        self.add(paper.scene_header(CRATE))

        # 1. the mechanism: a grid of trial planets, one of which we follow
        ax, labels = widgets.labeled_axes(
            [200, 2000, 200], [0, 1.0, 0.2], x_label="semi-major axis of the trial planet (AU)",
            y_label="eccentricity", y_rotate=True, numbers=True,
            x_length=10.5, y_length=4.2, shift_down=-0.3)
        dots = VGroup(*[Dot(ax.c2p(g["a"], g["e"]), radius=0.045, color=P.FG).set_opacity(0.55)
                        for g in grid])
        n_mass = d["grid_total"] // len(grid)
        self.play(Create(ax), FadeIn(labels), run_time=0.8)
        cap = layout.say(self, f"The paper simulated {d['grid_total']} trial planets: "
                               f"{len(grid)} orbits at {n_mass} masses", hold=False)
        self.play(FadeIn(dots, lag_ratio=0.01), run_time=1.6)
        timing.hold_to_read(self, cap, settle=0.2)

        nominal = Dot(ax.c2p(d["a"], d["e"]), radius=0.12, color=P.BLUE).set_z_index(4)
        nom_lab = plated(f"a = {d['a']:.0f} AU,  e = {d['e']:.1f},  "
                         f"{d['mass']:.0f} Earth masses", P.BLUE, font_size=18)
        nom_lab.next_to(ax.c2p(d["a"], 1.0), UP, buff=0.12)
        nom_lead = DashedLine(nom_lab.get_bottom(), nominal.get_top(), color=P.BLUE,
                              stroke_width=1.5, dash_length=0.06)
        nom_lab = VGroup(nom_lead, nom_lab)
        cap = layout.say(self, "Their nominal planet, the one this scene follows onto the sky",
                         cap, hold=False)
        self.play(dots.animate.set_opacity(0.25), FadeIn(nominal, scale=2.0), FadeIn(nom_lab),
                  run_time=1.0)
        timing.hold_to_read(self, cap, settle=0.2)
        self.play(FadeOut(VGroup(ax, labels, dots, nom_lab, cap)),
                  nominal.animate.move_to([-1.55, 0.6, 0]).set_opacity(0), run_time=0.8)
        self.remove(nominal)

        # 2. where that planet would be on the sky, and how bright
        m = sky.SkyMap(width=9.0, dec_range=(-60, 60), centre=(-1.55, 0.6, 0.0))
        ecl, gal = m.reference_curves()
        bright = [s for s in orbit if s["v_mag"] <= depth]
        faint = [s for s in orbit if s["v_mag"] > depth]
        path_b = m.dots(bright, color=P.RED, radius=0.04, opacity=0.95)
        path_f = m.dots(faint, color=P.TEAL, radius=0.04, opacity=0.95)
        peri = min(orbit, key=lambda s: s["r_au"])
        apo = max(orbit, key=lambda s: s["r_au"])
        peri_pt = m.p(peri["ra_deg"], peri["dec_deg"])
        apo_pt = m.p(apo["ra_deg"], apo["dec_deg"])
        peri_lab = plated(f"perihelion {peri['r_au']:.0f} AU,  V = {peri['v_mag']:.1f}", P.RED)
        # Set well below the path, where it runs flat, with a leader up to perihelion.
        peri_lab.move_to(m.p(peri["ra_deg"], -48.0))
        peri_lab = VGroup(DashedLine(peri_pt, peri_lab.get_top(), color=P.RED, stroke_width=1.5,
                                     dash_length=0.06), peri_lab)
        apo_lab = plated(f"aphelion {apo['r_au']:,.0f} AU,  V = {apo['v_mag']:.1f}", P.TEAL)
        apo_lab.next_to(apo_pt, UP, buff=0.3)
        key2 = m.legend([("ecliptic", P.ORANGE), ("galactic plane", P.PURPLE),
                         (f"brighter than V = {depth:.1f}", P.RED),
                         ("fainter", P.TEAL)], font_size=17)
        key2.next_to(m.frame, DOWN, buff=0.7)
        self.play(FadeIn(m), run_time=0.8)
        self.play(Create(ecl), Create(gal), FadeIn(key2), run_time=1.0)
        cap = layout.say(self, f"Its path across the sky, coloured by the depth of "
                               f"{d['wide_survey']}", hold=False)
        self.play(FadeIn(path_b, lag_ratio=0.02), FadeIn(path_f, lag_ratio=0.02), run_time=1.8)
        self.play(FadeIn(peri_lab), FadeIn(apo_lab))
        timing.hold_to_read(self, cap, settle=0.2)

        col_x = 4.95
        tally = readout("path already surveyable", f"{100 * d['orbit_fraction_wide']:.0f}%",
                        P.RED)
        tally.move_to([col_x, 1.6, 0])
        paper_note = layout.label(f"paper: {100 * published:.0f}%", font_size=18, color=P.FG)
        paper_note.next_to(tally, DOWN, buff=0.12)
        cap = layout.say(self, "Wide surveys could already see the red part of the path", cap,
                         hold=False)
        self.play(FadeIn(tally), FadeIn(paper_note))
        timing.hold_to_read(self, cap, settle=0.2)

        # 3. but the planet does not spend its time evenly along the path
        snaps = d["snapshots"]
        step = d["period_yr"] / len(snaps)
        snap_dots = VGroup(*[
            Dot(m.p(s["ra_deg"], s["dec_deg"]), radius=0.065,
                color=P.RED if s["v_mag"] <= depth else P.TEAL).set_z_index(3)
            for s in snaps])
        n_bright = sum(1 for s in snaps if s["v_mag"] <= depth)
        cap = layout.say(self, f"One dot every {step:,.0f} years: fast near perihelion, "
                               f"slow near aphelion", cap, hold=False)
        self.play(path_b.animate.set_opacity(0.2), path_f.animate.set_opacity(0.2),
                  FadeOut(peri_lab), FadeOut(apo_lab), run_time=0.6)
        self.play(LaggedStart(*[FadeIn(x, scale=1.8) for x in snap_dots], lag_ratio=0.12),
                  run_time=4.0)

        tally2 = readout("time spent fainter", f"{100 * d['time_share_too_faint']:.0f}%", P.TEAL)
        tally2.move_to([col_x, -0.55, 0])
        count = layout.label(f"{len(snaps) - n_bright} of {len(snaps)} dots", font_size=18,
                             color=P.FG)
        count.next_to(tally2, DOWN, buff=0.12)
        self.play(FadeIn(tally2), FadeIn(count))
        timing.hold_to_read(self, cap, settle=0.2)
        faint_v = [s["v_mag"] for s in snaps if s["v_mag"] > depth]
        cap = layout.say(self, f"So it most likely sits near aphelion, at V ≈ "
                               f"{min(faint_v):.1f} to {max(faint_v):.1f}", cap, hold=False)
        faint_dots = VGroup(*[x for x, s in zip(snap_dots, snaps) if s["v_mag"] > depth])
        self.play(LaggedStart(*[Indicate(x, color=P.TEAL, scale_factor=1.6) for x in faint_dots],
                              lag_ratio=0.05), run_time=2.0)
        timing.hold_to_read(self, cap, settle=0.0, extra=-1.6)
        self.play(FadeOut(cap), FadeOut(key2), run_time=0.4)

        layout.show_takeaway(
            self, "Most of the time the planet is faint, near aphelion, beyond the wide "
                  "surveys.", settle=1.5)
