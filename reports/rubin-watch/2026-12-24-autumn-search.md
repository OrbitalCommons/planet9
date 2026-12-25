---
date: 2026-12-24
kind: rubin-watch-linker
window: 2026-10-30..2026-12-22
selection: "NOT b_is_solar_system, Light static packet, diaSource.reliability > 0.9"
topics:
  - ftransfer_lsst_2026-12-24_998787   # batch 936, 10-30..11-10
  - ftransfer_lsst_2026-12-24_409717   # batch 937, 11-11..11-15
  - ftransfer_lsst_2026-12-24_997388   # batch 938, 11-27..12-21
  - ftransfer_lsst_2026-12-24_511485   # batch 935, 12-22
rows_landed: 527174
nights: 30
tiles: 107
tiles_with_3_nights: 38
candidates: 0
---

# Autumn 2026 slow-mover search

**Result: 0 candidates in 107 tiles.** This is a weak null. Only 38 tiles have
detections on the three nights the linker needs, and in crowded tiles it
misses bodies it should find. Use the per-tile efficiencies below, not the
candidate count.

## Data

Fink's LSST archive resumed on 2026-10-30. It holds no nights between
2026-07-15 and 2026-10-29.

The first job (batch 934) asked for all 30 nights at once. It was accepted but
never created a topic, and its log was gone when checked. Jobs over one alert
format each all worked. The nights span `lsst.v11_1` and `lsst.v11_2`, so
mixing formats is the likely cause; the log to prove it is lost.
`RUNBOOK-fink.md` now says to split jobs by format.

## Coverage

| | to 07-14 | to 12-22 |
|---|---|---|
| visits reconstructed | 1,933 | 3,921 |
| covered, deg² | 2,743 | 4,491 |
| ≥ 3 r visits, deg² | 865 | 1,418 |

The map pools the whole store, but the linker can't join spring to autumn.
Counting ≥ 3 r visits within one window gives 1,313 deg², and ≥ 3 r *nights*
within one window gives 690 deg². The hull entry uses the pooled count, so it
overstates what has been searched. In autumn alone, 724 deg² were visited on
≥ 3 nights in any band.

The hull headline does not move: 67% excluded, 80% ν-weighted.

## Completeness (40 injections per tile, d 300–1000 AU, V 20–23.5)

36 of the 38 tiles were measured. Recovery by number of detections:

| detections | recovered |
|---|---|
| 0–2 | 0 / 303 |
| 3–5 | 53 / 313 (17%) |
| 6–10 | 157 / 232 (68%) |
| ≥ 11 | 491 / 592 (83%) |

Most misses are bodies seen on too few nights.

## Crowding hides well-observed bodies

| tile | recovered | same visits, background removed |
|---|---|---|
| 0403 | 17/40 | 38/40 |
| 0564 | 19/40 | 40/40 |
| 0349 | not finished in 50 min | 39/40 |
| 0381 | not finished in 50 min | 39/40 |

So the background detections cause the misses. The probable mechanism is
`cluster_at_hypothesis`: it joins any two detections closer than
3″ + 1.5″/day × Δt, which is 84″ over this window, and takes connected
components. Unrelated detections chain onto the real body, and the mixed group
then fails the χ² gate. Tiles 0349 and 0381 average about 300 detections within
84″, against 11 and 20 for 0403 and 0564. **Treat 0349 and 0381 as
unsearched.** They hold half of this window's detections.

The July search used the same clustering, so its crowded tiles need the same
check.

## Per-tile efficiency

| tile | recovered | tile | recovered |
|---|---|---|---|
| 0336 | 18/40 | 0495 | 31/40 |
| 0349 | not measured | 0524 | 0/40 |
| 0367 | 14/40 | 0525 | 0/40 |
| 0368 | 21/40 | 0526 | 18/40 |
| 0381 | not measured | 0527 | 34/40 |
| 0397 | 26/40 | 0533 | 36/40 |
| 0398 | 20/40 | 0557 | 0/40 |
| 0399 | 17/40 | 0564 | 19/40 |
| 0400 | 28/40 | 0624 | 40/40 |
| 0403 | 17/40 | 0625 | 40/40 |
| 0429 | 24/40 | 0629 | 33/40 |
| 0430 | 18/40 | 0634 | 0/40 |
| 0431 | 31/40 | 0656 | 15/40 |
| 0461 | 15/40 | 0660 | 29/40 |
| 0462 | 35/40 | 0661 | 36/40 |
| 0463 | 37/40 | 0665 | 0/40 |
| 0492 | 0/40 | 0688 | 37/40 |
| 0493 | 4/40 | 0691 | 0/40 |
| 0494 | 8/40 | 0733 | 0/40 |

## Next

1. Cluster on position and drift rate together, so that a group must move
   consistently, and rerun both windows.
2. Count linkable sky per window and by distinct nights in the coverage map.
