# Planet Nine — *The Whole Sky* (manim film)

A long-form [manim](https://www.manim.community/) film explaining the physics
behind every paper reproduced in this workspace, assembled from one self-contained
scene module per topic. See issue #185 for the full design.

## Layout

```
animations/
  p9_manim/        shared style + reusable mobjects (theme, layout, plot, sky,
                   orbits, stage, widgets, timing, paper, cards, gauges,
                   contribution, acts), the film's data (dataio, ledger,
                   manifest, content: the preface Learn cards)
  ledger/<crate>.yaml         one dated entry per paper: citation, claim, what it
                              added, the gauge it moves, and how its reproduced
                              number compares with the published one
  scenes/
    preface/       orbital-mechanics + observational-astronomy primer (P00–P13)
    papers/<crate>/scene.py   one module per reproduced paper
    frame/         Invitation, Roadmap, Chapters, HowWeReproduce, the
                   act-closing trend scenes, Scorecard, Credits, and the
                   YouTube Thumbnail (a still, not in the film)
    synthesis/     what the reproductions say taken together
    finale/        where the planet can still hide, and what Rubin and a space
                   telescope would each take
    companions.py  auto-generated Claim_/Adds_/Learn_ beats and act cards/recaps
  p9_audio/        the soundtrack: synth (instruments), score (arrangement),
                   narration (reads narration/, speaks it)
  narration/       the voice-over, one line per scene, plus lexicon.yaml
                   (pronunciations); README.md there is the spec
  tools/contact_sheet.py      render a scene and tile frames for review
  tools/youtube.py            captions, description, title, tags and thumbnail
                              for an upload
  tests/           unit tests for the ledger comparison rules, the tally, the
                   chapter list, the narration files, the score and the
                   YouTube packager
  assembler.py     render every scene (cached per scene) and join the film
  soundtrack.py    add the score and narration: out/planet9_film_sound.mp4
  serve.py         stream out/ over HTTP with range requests
  manifest.yaml    ordered scene list: preface, papers by act and date (with
                   act markers), scorecard, synthesis, finale, credits
  STYLE.md         how a paper is put on screen
  EQUATIONS.md     the equations the scenes draw
  Makefile         render helpers
```

## Running order

P00Hook → Invitation (why look, and the decision the film works towards: how to
spend observing time on Cosmic Frontier Aperture1) → Roadmap →
Chapters → the rest of the preface → HowWeReproduce → five acts of papers, each
opened by an act card and closed by a recap (Acts I, II and IV also by a trend
scene that follows one quantity through every paper that moved it) → Scorecard
→ synthesis → finale → Credits. `make list` prints the order.

**Chapters.** A manifest entry with `chapter: <title>` opens a chapter, as does
every act. The assembler measures the rendered clips, writes each chapter's
start to `out/chapters.json`, and embeds the list in the MP4 as chapter
markers. The Chapters scene prints the same times, with the jumps marked
`shortcut:` in the manifest picked out (past the introduction, to the observing
plan, to the odds). Because that scene is part of the film it times, it is
marked `timeline: true` and rendered last; the assembler renders it again if
the measured times differ from the ones it drew, and fails if they do not
settle. A `timeline` scene must therefore run the same length whatever times
it shows. With `--only`, it is drawn with the times of the last full build.

`p9_manim/manifest.py` expands `manifest.yaml` into that order. Each paper
plays as `Claim_<crate>`, its scene, `Adds_<crate>`; each preface scene named
in `content.PREFACE_LEARNING` is followed by its `Learn_<scene>` card; each act
opens with `ActCard_<act>` and closes with `ActRecap_<act>`. All of these
companions are generated in `scenes/companions.py`. The manifest holds 21
preface scenes (17 with a Learn card), 119 papers (Act I 20, II 35, III 20,
IV 26, V 18), 3 trend scenes, 5 synthesis and 5 finale scenes. The 10 act
cards/recaps and the 3 framing clips (`HowWeReproduce`, `Scorecard`, `Credits`)
bring the expanded manifest to **421 clips**. These counts describe the source
manifest; an older render or upload can contain fewer clips.

The [2026-12-31 inventory](../reports/film-inventory-2026-12-31.md) records the
counts and their calculation; every paper crate now has a film entry.
Runtime must be measured from a complete render of that manifest; summing
stale clips or extrapolating from the original 76-paper film is not a current
runtime measurement.

## What each paper contributes

Every paper plays as three beats: its **claim** (dated on a ribbon of the whole
literature), its **scene**, and what it **added** — shown on one of four gauges
that run through the film (significance of the clustering, best-fit orbit,
fraction of predicted orbits ruled out, size of the sample), with the number
reproduced in this workspace set against the published one. See
[STYLE.md](STYLE.md).

Each comparison follows the rules in `p9_manim/ledger.py` `agreement()` (see
STYLE.md). The Scorecard tallies them with `acts.tally(ledger.entries())`; on
the 119 ledger entries and a fresh `make anim-data` (2026-12-31, main at
081b4ad, followed by the Oort footprint correction) that computes 38 within,
29 outside, 52 not compared:

```sh
PYTHONPATH=animations ~/.cache/p9-manim-env/bin/python3 -c "from p9_manim import acts, ledger; print(acts.tally(ledger.entries()))"
```

The film is **data-driven**: physics numbers come from the Rust crates (collected
into `animations/data/anim.json` by `cargo run --release -p p9-anim-data`), loaded by
`p9_manim.dataio`. Python only draws what Rust computed. The two space-strategy
finale scenes also read `figures/space_strategy.json`, written by
`cargo run --release -p p9-space-strategy`.

Use one `CARGO_TARGET_DIR` per worktree when regenerating `anim.json`: every
worktree builds `p9-anim-data` to the same binary path, so a shared target
directory lets one branch silently write another's exports. `make data` does
this for you.

## Setup

```bash
pip install --user -r animations/requirements.txt   # manim 0.20.1, PyYAML, kokoro-onnx
# needs system ffmpeg + LaTeX (latex/dvisvgm) + cairo, all standard.
```

`kokoro-onnx` and `soundfile` are only needed by `make sound`.

The Makefile uses a virtualenv at `~/.cache/p9-manim-env` if one exists.

## Tests

```bash
PYTHONPATH=animations ~/.cache/p9-manim-env/bin/python3 -m unittest discover -s animations/tests
```

Run from the repo root with a Python that has manim and PyYAML (the system
`python3` usually lacks manim). pytest is not installed in the manim env.

## Render

```bash
cd animations
make                      # list the targets
make data                 # regenerate data/anim.json from the Rust crates
make film                 # every scene at 480p15, joined: out/planet9_film.mp4
make film Q=h JOBS=6      # 1080p60: out/planet9_film_1080p60.mp4
make film ONLY='Scorecard|Roadmap'   # render the matching scenes only; no join
make sheet FILE=scenes/frame/scorecard.py SCENE=Scorecard   # /tmp/Scorecard.png
make scene FILE=scenes/preface/preface_a_foundations.py SCENE=P01Ellipse
make clean                # remove media/, out/ and this worktree's render cache
```

From the repo root, `make anim-data` and `make film` call the same targets.

`make film` caches each scene under `/tmp/p9film/<worktree>/`, keyed on the
scene file, `p9_manim/`, the ledger, the manifest, `scenes/companions.py`,
`anim.json` and `figures/space_strategy.json`, so only what changed is
rendered again. A scene that fails to render fails the build and no film is
written. Before joining, the assembler checks that every clip exists (ffmpeg
would stop at the first missing one and still exit 0); if any is missing,
usually because its inputs changed mid-render, it exits and asks for another
run. The film lands in `out/` (gitignored). Run under the Agent Portal, the
assembler and `soundtrack.py` also show their progress as a live bar
(`agent-portal progress`); without `agent-portal` on PATH they skip it.

## Sound

```bash
cd animations
make voice-model          # once: download the speech model (350 MB) to ~/.cache/p9-kokoro
make narration-check      # every scene has a line, placeholders resolve, word budgets
make sound                # out/planet9_film_sound.mp4, from the film `make film` wrote
make sound VOICE=bf_emma  # another Kokoro voice
```

`soundtrack.py` reads the clips the assembler joined, so the sound is cut to
the same frames as the picture; the picture is copied, not re-encoded. It has
two parts, both built locally with no network access.

**Narration.** `narration/*.yaml` holds one line per scene
([narration/README.md](narration/README.md) is the spec: length, voice, and how
a computed number is written as a `{path|format}` placeholder into `anim.json`
so the narrator never quotes a stale figure). The lines are spoken by
[Kokoro](https://github.com/thewh1teagle/kokoro-onnx), an 82M-parameter speech
model run on the CPU, and cached under `/tmp/p9film/<worktree>/voice/` by text,
voice and speed. A line starts half a second into its scene. One that runs
past the end of its scene is spoken again up to 25% faster; if it still does
not fit, the build fails and names it. `narration/lexicon.yaml` respells the
words Kokoro gets wrong.

**Score.** `p9_audio/score.py` synthesises the music from `p9_audio/synth.py`
(numpy oscillators, drums, filters, delay and reverb; no samples). The preface,
each act and the finale get their own tempo, key and drum feel, on a bar grid
that starts on the section's first frame. Inside a section the arrangement
follows the running order a bar at a time: claim cards thin to pad and
arpeggio, the paper's scene brings in drums, bass and a lead, the contribution
card settles. Each paper's progression, key offset, arpeggio and melody are
drawn from a generator seeded by its crate name, so the score is identical on
every build. A four-note bell figure (tonic, fifth, seventh, ninth) marks every
act card and Learn card. The score drops by about 9 dB under the narrator.

The mix levels are the three constants at the top of `soundtrack.py`.

## YouTube

```bash
cd animations
make film Q=h JOBS=10     # 1080p60; elapsed time depends on host and cache
make sound Q=h            # out/planet9_film_1080p60_sound.mp4: the file to upload
make youtube Q=h          # out/youtube/
```

`tools/youtube.py` writes what the upload form asks for besides the video:

- `captions.srt`: the narration as subtitles, cut from the same timings
  `soundtrack.py` uses (each line starts half a second into its scene and lasts
  as long as its cached speech), in cues of at most two 42-character lines.
- `description.txt`: the summary, the three jumps, and every chapter as a
  YouTube timestamp (`m:ss`, or `h:mm:ss` past the hour), which YouTube turns
  into chapters. Its numbers (paper count, tally, what survives, the reference
  plan's hours and odds) are read from the ledger, `anim.json` and
  `figures/space_strategy.json`.
- `title.txt`, `tags.txt`: fixed in the script; it checks YouTube's limits.
- `thumbnail.png`: `scenes/frame/thumbnail.py` at 1280x720.

Run it at the quality you upload: the timestamps come from that build's clips.

## Preface curriculum

Newton's ellipse and Kepler's laws (P00–P02) → orbital elements, incl. ϖ (P03)
→ outer-system geography to scale (P04) → the clustering clue (P05) →
precession (P06) → resonance (P07) → how Planet Nine sculpts the belt: the
orbit-averaged ring, the anti-aligned island, 4 Gyr of herding (P08) →
reflected light and thermal emission (P09–P10) → slow movers and selection bias
(P11) → indirect fingerprints: Cassini ranging and the solar obliquity (P12) →
the predicted orbits carved away survey by survey (P13). Targets a
physics-literate audience new to astro/orbital mechanics. Their numbers come
from `crates/p9-anim-data/src/preface/`, one module per scene file (the same
directory holds `finale.rs` for the finale).

Most preface scenes are followed by a Learn card. Its text lives in
`p9_manim/content.py` `PREFACE_LEARNING` as `{key, note, text}`: one key number
or symbol, a line saying what it is, and a short learning revealed sentence by
sentence. Numbers are written as placeholders such as
`{e_detection.reflected.v_600:.1f}`, filled from `anim.json -> preface`.
