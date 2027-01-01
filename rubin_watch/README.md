# Rubin Watch

Hitching the planet9 workspace into the live Rubin/LSST data ecosystem: new
distant-object discoveries flow into our statistical machinery, Rubin's
accumulating sky coverage flows into the search-hull/viability maps, and the
alert stream is mined for the ultra-slow movers (d ≳ 200 AU) that sit at the
edge of Rubin's own linking pipeline — the regime where Planet Nine lives.

This directory holds the operational census and coverage ledgers; run reports
live in `reports/rubin-watch/`. MPC/SBDB ingestion, coverage mapping, broker
intake and the slow-mover linker are implemented. The runbooks describe their
manual runs; `design/` records the architecture and remaining work.

## Why now

The December 2026 census now contains 486 objects, including 116 additions
since July. New detections and revised orbit solutions both change the live
statistics. **2025 LS2**, for example, meets the geometric ETNO cut but remains
provisional (a ≈ 505 AU, U = 5, 350-day arc in the December sync): geometric
membership alone does not establish a vetted orbit.

The watcher recomputes the live census statistics and flags differences from
the frozen paper samples. It does not automatically update those frozen
tables or re-fit the Planet Nine posterior; adoption remains a reviewed step.

## Document map

| Doc | Contents |
|---|---|
| [design/00-goals-and-requirements.md](design/00-goals-and-requirements.md) | Goals, non-goals, science requirements, success criteria |
| [design/01-architecture.md](design/01-architecture.md) | System architecture, dataflow, language split, repo layout |
| [design/02-layer1-mpc-watch.md](design/02-layer1-mpc-watch.md) | **Layer 1**: MPC/SBDB distant-object poller (Phase 1) |
| [design/03-layer2-coverage.md](design/03-layer2-coverage.md) | **Layer 2**: LSST coverage-to-date → search hull (Phase 2) |
| [design/04-layer3-broker-intake.md](design/04-layer3-broker-intake.md) | **Layer 3**: Fink/broker alert intake (Phase 3) |
| [design/05-layer4-slow-mover-search.md](design/05-layer4-slow-mover-search.md) | **Layer 4**: distance-hypothesis slow-mover linking (Phase 4) |
| [design/06-statistics-battery.md](design/06-statistics-battery.md) | What recomputes when a new object lands; delta reports |
| [design/07-schemas.md](design/07-schemas.md) | Ledger / candidate / coverage / alert-subset schemas |
| [design/08-operations.md](design/08-operations.md) | Runbooks, cadence, git/PR conventions, credentials, failure modes |
| [design/09-risks-open-questions.md](design/09-risks-open-questions.md) | Risk register, open questions, decision log |

## Phasing at a glance

| Phase | Layer | Needs | Value |
|---|---|---|---|
| 1 | MPC watch | nothing (public, verified live 2026-07-16) | most of the science, ~5% of the effort |
| 2 | Coverage map | Layer-1 plumbing | hull/viability stay honest as LSST eats the southern residual |
| 3 | Broker intake | **Fink registration (user action)** | raw material for Layer 4; coverage cross-check |
| 4 | Slow-mover search | Layers 2+3 | the one search nobody else is guaranteed to run |
| 5 | Streaming/SNAPS | broker APIs maturing | latency reduction only; not on critical path |

## Status

- 2026-12-28 — **Third MPC sync.** Ledger 486 → 533 minor planets
  (190 → 193 vetted, 296 → 340 provisional): 47 new, nothing promoted,
  demoted, renamed or retired, 2 discrepant between MPC and SBDB
  (2015 OB203, 2025 MA388). One new object is in the ETNO class
  (a ≥ 250, q ≥ 40): 2026 DE92 (a ≈ 623 AU, q = 51.4 AU), single-opposition
  (126-d arc, U = 7), so `provisional` and outside the vetted statistic.
  The three new vetted objects (2014 XU61, 2024 FX28, 2025 NE671) are not in
  the clustering cut, so every sample statistic is unchanged: vetted n = 19,
  R̄ = 0.229, Rayleigh p = 0.37; frozen baseline n = 10, p = 0.011.
  Vetted+provisional n = 28 → 29, R̄ = 0.126 → 0.094, p = 0.64 → 0.78.
  2026 DA94 (e = 1.000, q = 4.3 AU) passes the census cut on its formal
  a but is a near-parabolic orbit; it is tagged `watch_only`. See
  `reports/rubin-watch/2026-12-28-mpc.md`.
- 2026-12-24 (later) — **Linker fixed for crowded fields; both windows
  searched again: 0 candidates, 0 chance alignments.** Recovery of autumn
  bodies seen ≥ 11 times rose from 83% to 97%. See
  `reports/rubin-watch/2026-12-24-crowded-fields.md`.
- 2026-12-24 — **Autumn search run: 0 candidates, a weak null.** Fink's
  archive resumed on 10-30; 30 nights and 527k rows pulled. Coverage is now
  4,491 deg², 1,418 deg² with ≥ 3 r visits. Only 38 of 107 tiles have the
  three nights the linker needs, and injections show that crowded tiles hide
  well-observed bodies (0403: 17/40, against 38/40 without the background).
  See
  `reports/rubin-watch/2026-12-24-autumn-search.md`.
- 2026-12-09 — **Second MPC sync** (first since the seed). Ledger 370 →
  486 minor planets (184 → 190 vetted, 186 → 296 provisional): 116 new,
  of which 6 land in the ETNO class (a ≥ 250, q ≥ 40) — 2025 MC403
  (a ≈ 864 AU), 2026 EW147, 2026 HZ21, 2026 EP142, 2026 HP19, 2026 BT17 —
  all single-opposition (arcs 29–111 d, U 6–8), so all `provisional` and
  none enter the vetted statistic. Cut-defined vetted sample: n = 20 →
  19, R̄ = 0.175 → 0.229, Rayleigh p = 0.55 → 0.37; vetted+provisional
  n = 22 → 28, R̄ = 0.203 → 0.126, p = 0.41 → 0.64; frozen baseline
  unchanged within that archived run (n = 10, R̄ = 0.649, p = 0.011).
  A later membership audit corrected this reference to Brown 2017's ten
  (R̄ = 0.622242, p = 0.016684); it does not change the vetted-ledger result. **The vetted move is not a
  discovery effect**: it is entirely the demotion of 2015 DR370, whose
  selected JPL solution changed from a 4,080-day, 48-observation fit (U = 4)
  to a 5-day, 6-observation discovery-arc fit (U = 9, epoch in 2015).
  Fresh responses archived with the report confirm that MPC still retains
  101 observations over 2015–2026 and two oppositions, but assigns U = 8.
  This is a source-solution discrepancy, not evidence that the observations
  disappeared. Keep DR370 provisional: neither current source meets U ≤ 5.
  The earlier unarchived solution-date and uncertainty quotations are now
  independently supported by the saved JPL response. 2025 LS2 is now
  a = 505 ± 88 AU (SBDB, U = 5, 350-d arc), still provisional. Not in
  scope of the census cut: 2026 ED138 (Rubin's dwarf-planet candidate,
  a = 42.9 AU). See `reports/rubin-watch/2026-12-09-mpc.md`.
- 2026-07-23 — **First real 90-day slow-mover search run.** Diagnosed the
  silent Data Transfer failures (jobs gate each night on the statistics
  API; the LSST archive stalled at 07-14 — submitter now pre-checks),
  showed 3-night windows are vacuous at tile scale (no tile reaches 3
  nights), pulled selection-B over 45 nights / 90 days (813k rows),
  coverage → r-linkable 865 deg², and ran all 81 tiles: **0 candidates**
  after adding the physical drift gate (`DRIFT_MARGIN`; the ungated run's
  4 "candidates" carried drift 4–45× the bound-orbit ceiling). Per-tile
  SR-6 injections on real cadence recover with fitted d within ~5%. See
  `reports/rubin-watch/2026-07-23-first-90d-search.md`.
- 2026-07-19 (later still) — **Phase 4 (slow-mover linker) implemented.**
  Distance-hypothesis linking (300–1000 AU, ~580 hypotheses), drift-aware
  clustering, full-range 5-param refit, static/χ²/photometric gates,
  injection-recovery harness meeting SR-6 (≥ 90% at V ≤ 23) as a test.
  Live smoke: 4,509 real detections through DE421 → 0 candidates (correct
  for single-night data). The system now needs only multi-night
  selection-B pulls to begin the real search. See `RUNBOOK-linker.md`.
- 2026-07-19 (later) — **Phase 2 (coverage) implemented.** Store →
  `rubin_watch/lsst_coverage.json` (sparse, healpy-convention; Rust
  `ang2pix_ring` fixture-locked to healpy) → hull "LSST (to date)" entry
  with per-pixel linked depth (P(≥3) = 95%) and crowding exclusion →
  viability "to date" row. First real map: 1,187 deg² covered / 155 deg²
  linkable from one night; hull headline correctly unmoved. See
  `RUNBOOK-coverage.md`.
- 2026-07-19 — **First LSST Data Transfer landed** (Phase-3 volume spike
  complete). 45,185 SSO-tagged alert rows from one night, 100% extracted
  into the partitioned store, 0% contamination, all acceptance checks
  green — including a ledger cross-match: Rubin caught our tracked
  distant object **2014 JW80** (a = 138 AU) at z = 22.0. See
  `reports/rubin-watch/2026-07-19-lsst-transfer-spike.md`. (A first
  portal job failed in Fink's server-side date parsing — reported
  upstream; broker metadata showed their LSST transfers stalled for all
  users since 07-15.) Next: selection-B job + coverage-map builder.
- 2026-07-17 — **Fink access live** (Phase 3 opened). Registered both
  surveys with fink-client 11.0; topic inventories pulled via Kafka
  metadata; real alerts consumed from `fink_hostless_candidate_lsst`
  (LSST) and `fink_sso_ztf_candidates_ztf` (ZTF). Key fact: no LSST SSO
  livestream topic exists yet — Data Transfer is the LSST SSO path, as
  designed. See `RUNBOOK-fink.md` and
  `reports/rubin-watch/2026-07-17-fink-spike.md`. Next: first portal
  Data Transfer job (browser step) → volume spike.
- 2026-07-16 (later) — **Phase 1 implemented and seeded.**
  `crates/p9-rubin-watch` (`mpc-sync` subcommand) + `RUNBOOK-mpc.md`;
  ledger seeded with the live census (370 minor planets: 358 SBDB
  ∩/∪ 347 MPC-distant; comets excluded via `sb-kind=a` after their
  discoverer-name aliases poisoned the join). Inaugural delta report at
  `reports/rubin-watch/2026-07-16-mpc.md`: the cut-defined vetted ETNO
  sample is now n = 20 with R̄ = 0.175 (Rayleigh p = 0.55) vs the curated
  then-frozen 10-object baseline's R̄ = 0.649 (2.64σ; its incorrect Brown
  membership is now superseded by R̄ = 0.622242, 2.49σ) — the clustering question now has
  a live, reproducible dashboard. 11 gap-band and 61 Neptune-crossing-class
  curation candidates surfaced; posterior-staleness flag set (16-object
  sample diff). Fink scaffold at `scripts/rubin_watch/fink_pull.py`
  (blocked on registration).
- 2026-07-16 — design directory written. External endpoints verified: MPC
  `distant_extended.json.gz` (updates daily), JPL `sbdb_query.api`
  constraint queries, SBDB single-object lookups.

## Glossary

- **DIA / DIASource** — difference-image analysis; one detection on one
  visit's difference image. The atom of the alert stream.
- **ssObjectId** — Rubin's identifier linking a DIASource to a known solar
  system object; absence = "unassociated".
- **SSP** — Rubin's nightly Solar System Processing (tracklet-less linking,
  MPC submission, MPCORB/SSObject daily products).
- **Broker** — community service receiving the full alert stream (Fink,
  ALeRCE, ANTARES, Babamul, Lasair, Pitt-Google, AMPEL) or a filtered
  downstream (SNAPS, POI).
- **MPEC** — Minor Planet Electronic Circular; discovery/orbit announcements.
- **Tracklet** — intra-night pair/triplet of detections of one mover; P9-class
  objects move too little intra-night to form one (see design/05).
- **Stationary point** — epoch where a distant object's apparent motion
  crosses zero as Earth's reflex reverses; a linking hazard and a false-match
  source (see design/05).
- **ETNO** — extreme trans-Neptunian object; the geometric class cut is
  a ≥ 250 AU, q ≥ 40 AU. Vetted tier additionally requires at least two
  oppositions, an arc of at least 400 days, U ≤ 5 and e < 1 (see design/02).
- **PPDB / RSP** — Prompt Products Database / Rubin Science Platform
  (data-rights gated; deliberately not on our critical path).
