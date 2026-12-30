"""The scenes that tell the viewer what the film is for and how it is built.

Scenes: Invitation (after the hook: two planets found, one predicted, and the
decision the film works towards: how to spend a space telescope's time),
Roadmap (the whole literature on one ribbon, then the film's running order:
preface, five acts, scorecard, synthesis, finale), Chapters (where each part
starts, and the three jumps worth knowing) and HowWeReproduce (before Act I:
the three beats every paper gets, and what the mark beside a reproduced number
means, on one worked example).

Counts, dates and the worked example come from the ledger; the act titles,
the running order and the chapter list come from ``manifest.yaml``; the
telescope's name comes from ``figures/space_strategy.json``; the chapter times
are the assembler's measurement of the rendered clips.
"""
from collections import Counter

from manim import (
    DOWN,
    LEFT,
    RIGHT,
    UP,
    Arrow,
    Create,
    Dot,
    FadeIn,
    FadeOut,
    GrowArrow,
    LaggedStart,
    Line,
    RoundedRectangle,
    Scene,
    SurroundingRectangle,
    Text,
    Transform,
    VGroup,
)

import p9_manim as P
from p9_manim import acts, contribution, dataio, layout, ledger, manifest, timing

# The paper used as the worked example of a reproduction.
EXAMPLE = "p9-2021-ztf"

TRACK_NAMES = {
    "clustering": ("how significant the clustering is", P.GREEN),
    "orbit": ("the proposed orbit", P.BLUE),
    "excluded": ("how much of the prediction is ruled out", P.RED),
    "sample": ("how many distant objects are known", P.PURPLE),
}

# The road map's stops, left to right, and the y of the stop row.
STOP_Y = 1.9
PANEL_TOP = 1.0


def _ribbon(lit):
    """The publication ribbon with its year labels raised to 16 pt."""
    rib = contribution.ribbon(lit)
    for m in rib[1]:
        if isinstance(m, Text):
            m.scale(16 / 14)
    return rib


def _stop(text):
    lab = layout.label(text, font_size=18, weight="BOLD")
    box = RoundedRectangle(width=lab.width + 0.34, height=0.58, corner_radius=0.1,
                           color=P.MUTED, stroke_width=1.5).set_fill(P.TEAL, opacity=0.0)
    lab.move_to(box)
    return VGroup(box, lab)


def _panel(title, line, count, chips=None):
    """The detail under the active stop: a title, one line, a count, and the
    kinds of paper it holds."""
    parts = [layout.label(title, font_size=34, weight="BOLD"),
             layout.label(line, font_size=24)]
    if count:
        parts.append(layout.label(count, font_size=20, color=P.SUBTLE))
    if chips is not None:
        chips.scale(min(1.0, 12.4 / chips.width))
        parts.append(chips)
    g = VGroup(*parts).arrange(DOWN, buff=0.34)
    return g.move_to([0, PANEL_TOP, 0], aligned_edge=UP)


def _count(n, noun):
    return f"{n} {noun}{'' if n == 1 else 's'}"


def _world(name, how, col, seen=True):
    """A planet as a dot over its name and how it came to be known. One that
    nobody has seen is an empty ring."""
    dot = Dot(radius=0.24, color=col)
    if not seen:
        dot.set_fill(col, opacity=0.0).set_stroke(col, width=3)
    return VGroup(dot, layout.label(name, font_size=32, weight="BOLD"),
                  layout.label(how, font_size=22, color=P.SUBTLE)).arrange(DOWN, buff=0.24)


class Invitation(Scene):
    """Why anyone looks, and what this film is for: two planets found, one
    predicted, and the decision the film works towards."""

    def construct(self):
        papers = ledger.entries()
        scope = dataio.space_strategy()["telescope"]["name"]
        self.add(layout.scene_title("INVITATION", "Why look, and what this film is for"))

        uranus = _world("Uranus", "found by accident", P.TEAL)
        neptune = _world("Neptune", "found by calculation", P.PURPLE)
        p9 = _world("Planet9", "predicted, not yet seen", P.BLUE, seen=False)
        worlds = VGroup(uranus, neptune, p9).arrange(RIGHT, buff=1.4, aligned_edge=UP)
        worlds.scale(1.25).move_to([0, 0.5, 0])
        self.play(FadeIn(uranus, shift=UP * 0.15), run_time=0.7)
        cap = layout.say(self, "Uranus turned up by accident, in a survey of the stars.",
                         settle=1.6)
        self.play(FadeIn(neptune, shift=UP * 0.15), run_time=0.7)
        cap = layout.say(self, "Neptune was computed from Uranus's drift, then found "
                               "where the sums pointed.", cap, settle=1.6)
        self.play(FadeIn(p9, shift=UP * 0.15), run_time=0.7)
        cap = layout.say(self, "Planet9 is the same wager: a prediction waiting for a telescope.",
                         cap, settle=1.6)

        # The decision the film works towards: three inputs, one plan.
        question = layout.label("When, where and for how long should a space telescope look?",
                                font_size=30, weight="BOLD").move_to([0, 2.45, 0])
        inputs = VGroup(
            _beat_box(1, "THE SCIENCE", [f"{len(papers)} papers on Planet9,", "recomputed in code"],
                      P.GREEN, width=3.9),
            _beat_box(2, "THE SEARCHES", ["the sky that surveys", "have already ruled out"],
                      P.RED, width=3.9),
            _beat_box(3, "THE IMPACT", ["what each new hour", "of observing would add"],
                      P.TEAL, width=3.9),
        ).arrange(RIGHT, buff=0.45).move_to([0, 0.85, 0])
        plan_text = VGroup(
            layout.label(scope, font_size=24, color=P.PURPLE, weight="BOLD"),
            layout.label("observing time on a space telescope open to the community",
                         font_size=20),
        ).arrange(DOWN, buff=0.16)
        plan_box = RoundedRectangle(width=plan_text.width + 0.7, height=plan_text.height + 0.5,
                                    corner_radius=0.12, color=P.PURPLE, stroke_width=1.8)
        plan_box.set_fill(P.PURPLE, opacity=0.08)
        plan = VGroup(plan_box, plan_text).move_to([0, -1.55, 0])
        arrows = VGroup(*[
            Arrow(box.get_bottom(), [0.6 * box.get_x(), plan.get_top()[1], 0], buff=0.08,
                  color=P.SUBTLE, stroke_width=3, max_tip_length_to_length_ratio=0.2)
            for box in inputs
        ])

        self.play(FadeOut(worlds, shift=UP * 0.15), FadeOut(cap), run_time=0.5)
        self.play(FadeIn(question, shift=UP * 0.1), run_time=0.7)
        cap = layout.say(self, "This film exists to settle one practical question.", settle=1.6)
        self.play(LaggedStart(*[FadeIn(b, shift=UP * 0.1) for b in inputs], lag_ratio=0.35),
                  run_time=1.8)
        cap = layout.say(self, "It weighs the science, the searches already made, and what "
                               "new observing adds.", cap, settle=2.4)
        self.play(LaggedStart(*[GrowArrow(a) for a in arrows], lag_ratio=0.2),
                  FadeIn(plan, shift=UP * 0.1), run_time=1.2)
        cap = layout.say(self, "The answer is an observing plan for one space telescope.",
                         cap, settle=2.4)
        self.play(FadeOut(cap), FadeOut(VGroup(question, inputs, arrows)),
                  plan.animate.move_to([0, 0.6, 0]), run_time=0.7)
        layout.show_takeaway(self, "Curiosity asks where the planet is. "
                                  "This film works out where to point.", settle=3.0)


class Roadmap(Scene):
    """The whole literature on one ribbon, then the film's running order."""

    def construct(self):
        papers = ledger.entries()
        groups = manifest.groups()
        dark = _ribbon(lambda e: False)
        full = _ribbon(lambda e: True)
        base, years, ticks = dark
        self.play(FadeIn(base), FadeIn(years), run_time=0.6)
        count = layout.label(str(len(papers)), font_size=110, weight="BOLD")
        what = layout.label("papers on Planet9", font_size=32)
        when = layout.label(acts.date_span(papers), font_size=24, color=P.SUBTLE)
        census = VGroup(count, what, when).arrange(DOWN, buff=0.25).move_to([0, 0.5, 0])
        self.play(LaggedStart(*[Transform(t, lit) for t, lit in zip(ticks, full[2])],
                              lag_ratio=0.03),
                  FadeIn(census, shift=UP * 0.15), run_time=2.6)
        cap = layout.say(self, "Each tick on the ribbon is one paper, at its posting date.")

        # The running order as a row of stops.
        preface = groups["preface"]
        after_roadmap = [e for e in preface[[e["scene"] for e in preface].index("Roadmap") + 1:]
                         if not e.get("timeline")]
        film_acts = manifest.acts()
        stops = VGroup(_stop("PREFACE"), *[_stop(f"ACT {a['act']}") for a in film_acts],
                       _stop("SCORECARD"), _stop("SYNTHESIS"), _stop("FINALE"))
        stops.arrange(RIGHT, buff=0.32).move_to([0, STOP_Y, 0])
        if stops.width > 13.4:
            stops.scale_to_fit_width(13.4)
        links = VGroup(*[Line(a.get_right(), b.get_left(), color=P.MUTED, stroke_width=1.5)
                         for a, b in zip(stops[:-1], stops[1:])])
        self.play(FadeOut(census, shift=DOWN * 0.15), run_time=0.4)
        self.play(LaggedStart(*[FadeIn(s, shift=RIGHT * 0.1) for s in stops], lag_ratio=0.08),
                  Create(links), run_time=1.4)

        panel = None
        active = None

        def visit(k, new_panel, lit=None):
            nonlocal panel, active
            anims = [stops[k][0].animate.set_stroke(P.TEAL, width=2.4).set_fill(P.TEAL, 0.18)]
            if active is not None:
                anims.append(stops[active][0].animate.set_stroke(P.MUTED, width=1.5)
                             .set_fill(P.TEAL, 0.0))
            if lit is not None:
                target = _ribbon(lit)[2]
                anims += [Transform(t, s) for t, s in zip(ticks, target)]
            if panel is not None:
                self.play(FadeOut(panel, shift=LEFT * 0.2), run_time=0.3)
            self.play(*anims, FadeIn(new_panel, shift=LEFT * 0.2), run_time=0.6)
            timing.hold_to_read(self, *new_panel[:2], settle=0.3)
            panel, active = new_panel, k

        cap = layout.say(self, "The film opens with the physics the papers take for granted.",
                         cap, hold=False)
        visit(0, _panel("Preface", "Orbits, resonance, and how a distant planet is found",
                        _count(len(after_roadmap), "short scene")), lit=lambda e: False)

        cap = layout.say(self, "Then five acts, each asking one question of the papers.", cap,
                         hold=False)
        for k, act in enumerate(film_acts, start=1):
            crates = {e["crate"] for e in act["papers"]}
            visit(k, _panel(f"Act {act['act']}", act["title"],
                            f"{_count(len(act['papers']), 'paper')}, "
                            f"{acts.date_span(act['papers'])}",
                            acts.kind_chips(act["papers"], font_size=18)),
                  lit=lambda e, crates=crates: e["crate"] in crates)

        k = len(film_acts) + 1
        cap = layout.say(self, "Then the reckoning: how our numbers landed, and what they add up to.",
                         cap, hold=False)
        visit(k, _panel("Scorecard", "Every recomputed number against the published one",
                        _count(len(papers), "paper")), lit=lambda e: True)
        visit(k + 1, _panel("Synthesis", "What the papers show when set side by side",
                            _count(len(groups["synthesis"]), "scene")))
        visit(k + 2, _panel("Finale", "Where the planet can still hide, and how to look",
                            _count(len(groups["finale"]), "scene")))
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(
            self, "Each paper gets three beats: its claim, our recomputation, what it added.",
            settle=1.0)


class Chapters(Scene):
    """Where each part of the film starts, and the jumps worth knowing. The
    times are the assembler's measurement of the film this scene is part of,
    so nothing here may change length with them."""

    def construct(self):
        starts = manifest.chapter_starts()
        self.add(layout.scene_title("CHAPTERS", "Where to jump in"))

        rows, jumps = VGroup(), VGroup()
        for k, c in enumerate(manifest.chapters()):
            col = P.TEAL if c["shortcut"] else P.FG
            when = manifest.clock(starts[c["scene"]]) if c["scene"] in starts else "-:--:--"
            y = 2.95 - 0.43 * k
            time = layout.label(when, font_size=22, color=col, weight="BOLD")
            time.move_to([-4.6, y, 0], aligned_edge=RIGHT)
            title = layout.label(c["title"], font_size=22, color=col)
            title.move_to([-4.2, y, 0], aligned_edge=LEFT)
            row = VGroup(time, title)
            if c["shortcut"]:
                note = layout.label("←  " + c["shortcut"], font_size=20, color=col, weight="BOLD")
                row.add(note.move_to([2.4, y, 0], aligned_edge=LEFT))
                jumps.add(row)
            rows.add(row)
        rows.set_x(0)

        self.play(LaggedStart(*[FadeIn(r, shift=RIGHT * 0.1) for r in rows], lag_ratio=0.08),
                  run_time=2.0)
        cap = layout.say(self, "These are the film's chapters, with the time each one starts.",
                         settle=1.6)
        # The first jump skips the introduction; the rest lead to the answer.
        frames = [SurroundingRectangle(g, color=P.TEAL, buff=0.09, corner_radius=0.06,
                                       stroke_width=1.6) for g in (jumps[0], jumps[1:])]
        self.play(Create(frames[0]), run_time=0.6)
        cap = layout.say(self, "Know the physics already? Jump straight to Act I.", cap,
                         settle=1.6)
        self.play(Create(frames[1]), run_time=0.6)
        cap = layout.say(self, "Only here for the answer? The plan and the odds close the film.",
                         cap, settle=1.6)
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(self, "The same chapters are marked in the video file, "
                                  "for players that can jump.", settle=2.0)


def _beat_box(step, name, body, col, width=4.1):
    """One of the three beats: a numbered name over the example's content."""
    head = layout.label(f"{step}  {name}", font_size=20, color=col, weight="BOLD")
    text = VGroup(head, *[layout.label(line, font_size=18) for line in body])
    text.arrange(DOWN, buff=0.14)
    box = RoundedRectangle(width=width, height=1.55, corner_radius=0.12, color=col,
                           stroke_width=1.6).set_fill(col, opacity=0.07)
    text.move_to(box)
    return VGroup(box, text)


class HowWeReproduce(Scene):
    """What "reproduced here" means: the three beats every paper gets, one
    reproduced number set against the published one, and the marks the film
    uses for the outcome."""

    def construct(self):
        papers = ledger.entries()
        example = ledger.entry(EXAMPLE)
        self.add(layout.scene_title("METHOD", "How every paper is checked"))

        claim = _beat_box(1, "CLAIM", [example["cite"], example["headline"]], P.FG)
        scene = _beat_box(2, "SCENE", ["recomputed by its own crate", example["crate"]], P.PURPLE)
        adds = _beat_box(3, "ADDS", ["what the field learnt,", "our number beside theirs"],
                         P.GREEN)
        chain = VGroup(claim, scene, adds).arrange(RIGHT, buff=0.55).move_to([0, 2.05, 0])
        arrows = VGroup(*[
            Arrow(a.get_right(), b.get_left(), buff=0.06, color=P.SUBTLE, stroke_width=3,
                  max_tip_length_to_length_ratio=0.35)
            for a, b in ((claim, scene), (scene, adds))
        ])
        self.play(FadeIn(claim, shift=RIGHT * 0.1), run_time=0.6)
        cap = layout.say(self, "Every paper plays in three beats. First, what it claims.")
        self.play(GrowArrow(arrows[0]), FadeIn(scene, shift=RIGHT * 0.1), run_time=0.7)
        cap = layout.say(self, "Then a scene drawn from numbers our own code recomputed.", cap)
        self.play(GrowArrow(arrows[1]), FadeIn(adds, shift=RIGHT * 0.1), run_time=0.7)
        cap = layout.say(self, "Then what it added, with our number beside the paper's.", cap,
                         hold=False)

        result = contribution.result_row(example)
        result.scale(1.3).move_to([0, 0.15, 0])
        self.play(FadeIn(result, shift=UP * 0.1), run_time=0.7)
        timing.hold_to_read(self, cap, settle=0.6)

        # The mark this result earns, and why.
        status = acts.status(example)
        glyph, col, meaning = acts.MARKS[status]
        mark = layout.label(glyph, font_size=60, color=col, weight="BOLD")
        mark.next_to(result, RIGHT, buff=0.45)
        ring = SurroundingRectangle(mark, color=col, buff=0.14, corner_radius=0.1)
        self.play(FadeIn(mark, scale=1.4), Create(ring), run_time=0.7)
        verdict = ("inside our comparison tolerance, so it earns" if status == acts.WITHIN
                   else "outside our comparison tolerance, so it is marked")
        cap = layout.say(self, f"Here ours lands {verdict} {glyph}.", cap)

        legend = acts.mark_legend(papers).scale(1.2).move_to([0, -1.25, 0])
        self.play(FadeIn(legend, shift=UP * 0.1), run_time=0.7)
        counts = acts.tally(papers)
        cap = layout.say(self, f"Across all {len(papers)} papers, {counts[acts.UNCOMPARED]} "
                               "have results we cannot compare like-for-like.", cap)

        moved = Counter(t for e in papers for t in ledger.TRACKS if e.get(t))
        gauges = VGroup(*[contribution.chip(f"{moved[t]}  {name}", c)
                          for t, (name, c) in TRACK_NAMES.items()])
        gauges.arrange_in_grid(rows=2, buff=(0.3, 0.18)).scale(1.25).move_to([0, -2.05, 0])
        self.play(FadeOut(VGroup(result, mark, ring)), legend.animate.move_to([0, 0.35, 0]),
                  run_time=0.6)
        gauges.move_to([0, -0.85, 0])
        self.play(LaggedStart(*[FadeIn(g, shift=UP * 0.08) for g in gauges], lag_ratio=0.25),
                  run_time=1.4)
        cap = layout.say(self, "The Adds beat moves one of four running gauges.", cap)
        self.play(FadeOut(cap), run_time=0.3)
        layout.show_takeaway(self, "Every reproduced number comes from this repository; "
                                  "published values stay labelled as paper results.", settle=1.0)
