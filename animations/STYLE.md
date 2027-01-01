# Film style guide: one paper, three files

Every reproduced paper appears in the film as three beats:

1. **Claim** (auto-generated) – the date on the publication ribbon, the citation,
   the headline and the claim under test.
2. **Scene** (`scenes/papers/<crate>/scene.py`) – the physics and the paper's
   actual result, drawn from numbers the reproduction crate computed.
3. **Adds** (auto-generated) – what the field knew after the paper that it did
   not know before, shown on the gauge the paper moves, with the workspace's
   reproduced number next to the published one.

Beats 1 and 3 are generated from the ledger entry. A paper therefore owns exactly
three files:

| file | what it holds |
|---|---|
| `animations/ledger/<crate>.yaml` | citation, date, kind, headline, claim, adds, gauge payload, result readout |
| `crates/p9-anim-data/src/papers/<crate_with_underscores>.rs` | `pub fn export() -> Value`: every number the scene and ledger draw |
| `animations/scenes/papers/<crate_with_underscores>/scene.py` | the scene |

`scenes/papers/p9_2021_ztf/` is the reference implementation of all three.

## Ground rules

- **Python draws, Rust computes.** Every plotted series and every quoted number
  comes from the paper's export in `anim.json -> papers -> <crate>`, produced by
  calling the reproduction crate's own functions. Published values appear only
  as labelled comparisons (`published:` in the ledger, or a "paper: X" label).
  No synthetic stand-in data, no `rng.normal` decoration posing as results, and
  no fallback constants for a missing export: if the export is missing the
  scene should fail loudly. The one exception is the film's own timestamps in
  the Chapters scene, which the assembler measures from the rendered clips
  (`out/chapters.json`).
- **Show the result, not a cartoon of it.** Prefer the real sky map, the real
  sample, the computed curve or histogram over a schematic bar or arrow. A
  schematic is fine for explaining a *mechanism*; it must then be followed by
  the computed result.
- **Say what is new.** The scene should make the paper's specific contribution
  visible: what was measured, excluded, predicted or refuted, and by how much.
- **Disagreement is content.** If the reproduction lands away from the published
  number, show both. Do not tune, and do not hide it.
- **Citations come from the ledger**, which was checked against arXiv. Where a
  crate's docs name different authors or a different title, the ledger wins.

## Ledger entry

```yaml
crate: p9-2021-ztf
cite: Brown & Batygin (2021)        # verified against arXiv; do not change
title: ...                          # verified against arXiv; do not change
arxiv: '2110.13117'
date: 2021-10                       # arXiv posting month
kind: search                        # evidence discovery critique dynamics indirect
                                    # search forecast physical alternative review
headline: First big bite out of the search    # <= 45 characters
claim: One sentence, <= 170 characters: what the paper sets out to show.
adds: One or two sentences, <= 260 characters: what the field knew afterwards
  that it did not know before. Concrete and quantitative.
track: excluded                     # the gauge shown in the Adds beat, or none
excluded: {label: ZTF, cumulative: '@cumulative'}
result: {label: predicted orbits ruled out, key: ztf, fmt: pct1, published: 0.564}
```

A value written `'@key'` is read from the paper's Rust export. Use it for every
number the crate can compute.

Gauge payloads (a paper may carry several; `track` picks the one displayed):

| payload | fields | meaning |
|---|---|---|
| `clustering` | `sigma`, `stance` (`pro`/`con`), `label` | one-sided Gaussian significance this paper assigns to the orbital clustering; `con` for analyses that find it consistent with selection bias |
| `orbit` | `mass` (M⊕), `a` (AU), `e`, `i` (deg) | the paper's best-fit perturber |
| `excluded` | `cumulative`, `label` | fraction of the Brown & Batygin (2021) predicted orbits ruled out by direct searches up to and including this paper |
| `sample` | `n`, `what` | number of distant objects the inference rests on after this paper |

Only attach a payload the paper really moves. Most dynamics, indirect, physical
and alternative papers have `track: none`; their Adds beat is the text plus the
result readout.

`result.fmt` is one of `pct0 pct1 pct2 sigma deg au mearth mag` or a Python
format spec such as `'{:.2f} km'`. Comparison precedence is:

1. `comparison: '@comparison'` resolves the Rust-exported object
   `{kind, within, note}`. `within` is a boolean for upper/lower limits or
   ranges (the paper's bound, testing our value) and for an `interval` (our
   small-count confidence interval, testing the paper's value), or null for
   context-only quantities. Null means UNCOMPARED:
   neutral colour, no tick/delta, and exclusion from comparison counts and
   the Scorecard ratio axis. Limits/ranges have a verdict but no ratio;
   the Adds row describes the bound and shows `note` in SUBTLE text.
2. `tolerance_absolute` compares the unrounded native-unit difference.
   For fractions, `0.005` means 0.5 percentage points; for angles, `1.0`
   means one degree. Include a one-line YAML comment justifying the value
   from uncertainty, rounding or explicitly stated display precision.
3. Otherwise `tolerance` (default 0.05) is a relative tolerance:
   `abs(reproduced / published - 1) <= tolerance`. A zero published point
   cannot be compared relatively; absolute comparison still works. With no
   tolerance field, two formats get their own default: a `sigma` result is
   compared absolutely within 0.2σ, and a `pct*` result whose published value
   is above 50% is compared relatively on its complement (1 − x), so 98.7%
   against 99.6% is a factor of three in what is left over, not a 1% match.

Do not specify both tolerance fields. An exported comparison overrides either.
For near-100% clustering confidence, export and compare the tail probability
instead. Absolute tolerance must not conceal unlike samples or run lengths;
use a context-only comparison for those. The rules live in
`p9_manim/ledger.py` `agreement()`; the reasoning behind them is in
`reports/film-ledger-tolerance-audit-2026-12-09.md`. The Scorecard's ±20%
band is a display guide (how many point ratios land that close), not a
tolerance; each point's colour follows its own comparison rule.

An Adds gauge starts from `ledger.shown_before`: earlier papers that the film
has also already played, so a gauge never quotes a paper from a later act.

## Scene anatomy

```python
class Ztf2021(Scene):
    def construct(self):
        d = (dataio.section("papers") or {})[CRATE]   # fail loudly if missing
        self.add(paper.scene_header(CRATE))           # headline + citation strip
        ...                                           # 2-4 visual beats
        layout.show_takeaway(self, "One sentence.")   # always last
```

- Length 25–50 s. Two to four beats, each one idea, each with a caption put up
  by `layout.say`, which holds it for reading time and returns it so the next
  caption can replace it (`cap = layout.say(self, "...", cap)`).
- A caption is one plain sentence a newcomer can read once. `say` adds the full
  stop if it is missing and refuses a caption wider than the frame: shorten
  the sentence rather than shrinking the text.
- Keep something moving. Draw curves in, grow bands, crossfade between stages;
  do not leave a finished picture on screen with only the caption changing, and
  do not hold a static frame after the takeaway beyond its reading time.
- The takeaway states the result: the reproduced number, beside the paper's
  when they differ.
- No title card and no hypothesis/conclusion text cards inside the scene: the
  Claim and Adds beats carry those.
- Keep the class name listed in `manifest.yaml`.

### Text

- Nothing the viewer must read is smaller than 16 pt, tick labels included.
- `P.FG` for primary text, `P.SUBTLE` for secondary text that must still be
  read (ticks, units, "paper: X" comparisons), a semantic colour when the text
  names a coloured thing. `P.MUTED` is too dim for text.
- A number from the paper is labelled as such ("paper: 78%"); an unlabelled
  number is ours.
- On screen the planet is typeset "Planet9", or "P9" where space is short. A
  published paper's title keeps its own spelling, and the narration says
  "Planet Nine".

### Frame and safe zones

The frame is 14.2 wide by 8.0 high, origin at the centre.

| zone | y range | use |
|---|---|---|
| header | above 3.4 | `paper.scene_header` only |
| stage | −2.7 to 3.1 | all figures, legends, equations |
| caption | below −2.7 | `layout.say`, `layout.show_takeaway` (the takeaway box reaches up to −2.7) |

Nothing may overlap anything else. In particular keep legends off the data,
equations off the labels, and axis labels clear of the caption zone (raise the
axes with a negative `shift_down` when a takeaway follows).

### Colour meaning

| colour | meaning |
|---|---|
| `P.BLUE` | Planet Nine itself |
| `P.GREEN` | observed objects and measurements |
| `P.RED` | ruled out, excluded, null |
| `P.ORANGE` | perturbation signatures; the ecliptic |
| `P.PURPLE` | surveys and instruments; the galactic plane |
| `P.TEAL` | forecasts; still viable |
| `P.MUTED` | furniture: axis lines, frames, dimmed history. Never text |
| `P.SUBTLE` | secondary text |

### Helpers

| helper | use |
|---|---|
| `sky.SkyMap` | RA/Dec map, east left: `.reference_curves()`, `.dots()`, `.dec_band()`, `.box()`, `.cells()`, `.polyline()`, `.legend()`, `.p(ra, dec)` |
| `plot.Plot` | the default for curves and bands: hand-placed ticks in sans text, linear or log axes, `.p(x, y)`, `.curve()`, `.hline()`, `.vline()`, `.band()` |
| `widgets.labeled_axes(..., numbers=True, y_rotate=True)` | manim axes, still needed for `widgets.histogram`; axes cross at the lower-left corner of the ranges (`cross_at_zero=True` for a signed plot) |
| `widgets.histogram`, `widgets.curve`, `widgets.marker_line` | data on `labeled_axes` |
| `orbits.*` | Sun, Kepler ellipses, apse arrows, real ETNO swarms, precession |
| `layout.label` | every small text (kerning-safe) |
| `layout.centred_lines` | wrapped text with each line centred |
| `layout.count_word(n, capital=False)` | an exported count written as prose ("six"), digits above twelve; never type the word |
| `layout.say`, `layout.show_takeaway` | caption zone |
| `layout.scene_title` | header of a scene that is not a paper (preface, act trends, finale) |
| `stage.*` | hand-drawn figures, mostly in the preface: polylines, label panels, a linear frame, `stage.plot_axes` (hand-ticked axes with readable labels, also used by paper scenes) |
| `layout.explain_equation` | term-by-term equation walk; at most one per scene, placed on the stage with nothing else showing behind it |
| `paper.result_readout` | a boxed number |
| `timing.hold_to_read` | reading-paced holds |

A helper only one scene uses stays in that scene's file; once a second scene
needs it, move it into `p9_manim/` instead of copying it.

## Checking a scene

```bash
export CARGO_TARGET_DIR=$HOME/.cache/p9-target-<worktree>   # one per worktree, see below
cargo run --release -p p9-anim-data            # from the repo root: refresh anim.json
cd animations
python3 tools/contact_sheet.py scenes/papers/<crate>/scene.py <SceneClass> --frames 12 --out /tmp/<crate>.png
python3 tools/contact_sheet.py scenes/companions.py Claim_<crate> --frames 4 --out /tmp/<crate>_claim.png
python3 tools/contact_sheet.py scenes/companions.py Adds_<crate>  --frames 6 --out /tmp/<crate>_adds.png
```

Open each PNG and look at every frame. A scene is done when nothing overlaps or
runs off the frame, every number on screen traces to the export, the text is
readable at 480p, and the three beats tell one story.

`make -C animations data` and `make -C animations sheet FILE=... SCENE=...` do
the same with the right paths: `data` sets a per-worktree `CARGO_TARGET_DIR`
(`~/.cache/p9-target-<worktree>`) unless one is already set, and `sheet` runs
under `timeout` with the manim virtualenv on `PATH`.

Every worktree builds `p9-anim-data` to the same binary path, so worktrees that
share a `CARGO_TARGET_DIR` overwrite each other's binary and `cargo run` can
silently write another branch's exports. Give each worktree its own target
directory, and confirm your paper's keys are in `anim.json` before rendering.
Wrap renders in `timeout`: manim occasionally deadlocks.
