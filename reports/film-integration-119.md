# 119-paper film integration check

Tested revision: `173698c3698f4d2dcf9f83a92e8716d8812907df` (main after #512),
in the isolated `astra-traces` worktree. This is a low-quality integration test,
not a release or a YouTube-package rebuild. Later main changes #513, #515 and
#516 were not part of the rendered baseline.

## Film and narration

- `make film Q=l JOBS=4`: **421/421 unique clips rendered and joined; zero scene failures**.
  Chapters was rendered twice to settle its displayed timestamps.
- Render/join wall time: **3,192 seconds (53 minutes 12 seconds)**.
- Playback: **9,970.33 seconds (2 hours 46 minutes 10.33 seconds)**.
  FFprobe reports 9,970.325130 seconds of video and 9,970.330013 seconds for the
  container; all 13 chapter boundaries match the assembly metadata.
- Initial narration check: 421 entries, no missing entries or invalid placeholders,
  but 20 word-budget warnings. The check returns success despite those warnings.
- Initial sound run: all 421 lines synthesized in **794.95 seconds (13 minutes
  14.95 seconds)**, then stopped before mixing on nine actual speech overruns.
- Repair: shorten 21 narration passages (the 20 warnings plus the stacking
  overrun), retaining numerical placeholders and the relevant comparison caveats.
  Also remove the stale TESS claim that our grid needs more paths: its grid and
  injection recovery are algorithm checks, not real-frame completeness.
- Repaired narration check: **421 entries, zero word-budget warnings**.
  All **25 Python tests pass**. No visual scene, ledger, Rust export, render timing
  or speech-overrun threshold was changed. The mux fix below changes chapter handling only.

Final full sound build with the timescale fix: **success**, **311.11 seconds
(5 minutes 11 seconds)** using the narration cache. All 421 spoken lines fit.
All 13 chapter titles and boundaries match the assembly timeline within 10 ms;
video is 9,970.325000 seconds and audio 9,970.325011 seconds. The entire final
video and audio decoded successfully with **zero diagnostics**. There are no
remaining sound-build or chapter warnings.

Initial spoken failures (seconds are the sound tool's rounded diagnostics):

| Scene | Excess | Attempted speech rate |
| --- | ---: | ---: |
| Adds_p9_2016_sheppard_etnos | 0.1 s | 1.07 |
| Constraints2016 | 0.9 s | 1.22 |
| Commensurabilities2016 | 0.3 s | 1.24 |
| Adds_p9_2021_oort_cloud | 0.5 s | 1.15 |
| RadialDistribution2023 | 0.9 s | 1.25 |
| Adds_p9_2016_obliquity | 0.3 s | 1.25 |
| Adds_p9_2016_cowan_thermal | 0.1 s | 1.22 |
| WiseSearch2018 | 0.4 s | 1.09 |
| Adds_p9_2025_stacking | 0.0 s (positive before rounding) | 1.05 |

## Chapter mux defect found after speech repair

The first repaired sound build completed in 332.92 seconds, but FFprobe exposed
corrupted chapter markers: the first seven of thirteen were wrong despite correct
video/audio durations. FFmpeg emitted six `Application provided duration ... is
invalid` warnings while inheriting the silent MP4 chapter track. The mux path was
inherited from #377 (`320fa768`), not a recent peer change.

The film environment uses **FFmpeg 9.1**, while the system executable is 6.1.1.
A lossless remux with system FFmpeg preserved chapters, but an explicit chapter
metadata input alone did not fix the 9.1 build. Controlled probes using the actual
9.1 binary reproduced the corruption with both inherited and explicit chapters.
Adding **`-movie_timescale 1000`** to the original mux preserved all thirteen titles
and boundaries within 1 ms, without warnings; setting only the video-track
timescale did not. The committed fix pins the movie timescale to milliseconds.
No chapter metadata rebuild or extra encode pass is needed. Speech fitting and
audio/video timelines are not relaxed to hide failures.

A full silent-video decode initially produced one duplicate DTS warning in the
null validator's default frame timebase. Repeating the decode with
`-fps_mode passthrough -enc_time_base -1` completed with no diagnostics: this was
validation-output timestamp rounding, not a video decoding error.

## Changed narration and provenance

The causes are longer narration relative to existing clip durations, not renderer
exceptions. Source attribution comes from blame of each baseline narration block;
a PR listed here supplied some of its wording, not necessarily its entire text.
Recent p9-astra changes include #428, #431, #479, #485, #490, #500, #505 and #510;
p9-opus changes include #493, #504, #508 and #509. Older inherited #377 passages
also failed. No other session's work was modified or interrupted.

| Scene | Words before → after / budget | Baseline source PRs |
| --- | --- | --- |
| Adds_p9_2021_oort_cloud | 47 → 34 / 43 | #377, #490 |
| Adds_p9_2024_oort_selfgrav | 64 → 40 / 56 | #377, #481 |
| Constraints2016 | 88 → 65 / 74 | #377, #479 |
| Adds_p9_2016_sheppard_etnos | 67 → 46 / 53 | #377, #493 |
| ApsidalClustering2026 | 81 → 66 / 77 | #377 |
| Adds_p9_2026_apsidal_clustering | 84 → 42 / 57 | #377, #508, #509 |
| Commensurabilities2016 | 83 → 61 / 67 | #377, #485, #505 |
| Adds_p9_2016_secular_resonance | 64 → 44 / 58 | #377, #493, #504 |
| SecularDynamics2018 | 104 → 82 / 103 | #377, #462 |
| Adds_p9_2018_resonance | 65 → 48 / 59 | #377, #480 |
| LsstStrategy2023 | 100 → 66 / 88 | #377, #483 |
| Adds_p9_2024_panstarrs | 41 → 26 / 39 | #377 |
| Adds_p9_2025_stacking | 37 → 27 / 38 | #377, #478 |
| Adds_p9_2023_mond_efe | 65 → 47 / 54 | #377, #493 |
| PlanetY2025 | 104 → 74 / 94 | #377, #510 |
| RadialDistribution2023 | 82 → 63 / 72 | #425, #428 |
| Adds_p9_2016_obliquity | 48 → 28 / 36 | #377, #500 |
| CowanThermal2016 | 89 → 68 / 86 | #377, #431 |
| Adds_p9_2016_cowan_thermal | 39 → 25 / 35 | #377, #431 |
| WiseSearch2018 | 83 → 59 / 70 | #377 |
| TessShiftstack2020 | 91 → 65 / 73 | #377 |

## Visual sample

Every frame in eleven 12-frame contact sheets (132 frames total) was inspected:
Roadmap, DesCatalog2021, CmbOptical2018, SmallSpacecraft2023, EarthClass2026,
OrbitDisruption2026, FlybySurvival2026, PlanetY2025, UranusRanging2023,
Adds_p9_2026_apsidal_clustering and Scorecard. No sampled text overlap or frame
overflow was found. The DES gauge label fits beside the other studies. The
Scorecard displays **41 match / 32 differ / 46 uncompared**, totaling 119 papers.
This is sampled visual inspection, not a claim that every frame of the film was
reviewed. The timestamp label in the upper left is a contact-sheet overlay.

Local evidence is retained in `/tmp/p9-film-integration/`: result JSONs, timing
logs, narration before/after counts, baseline git-blame extracts, and
`sheets/<Scene>.png` plus JSON timestamps and source paths. The sheets were
extracted from the completed clips; successful scenes were not rendered again.

## Disk and isolation

Only this worktree's output and `/tmp/p9film/astra-traces` cache were used.
The minimum observed free space during the full render was **8.30 GiB**, above
the required 6 GB floor. No other worktree's `animations/out` was touched.

Cleanup removed this worktree's intermediate clip/voice cache (781,744,499 bytes
of files); free space afterward was **10.33 GiB**. The two assembled test films
remain in this worktree's `animations/out`, along with the evidence under `/tmp`.
No generated media, cache, or `anim.json` is included in this change.
