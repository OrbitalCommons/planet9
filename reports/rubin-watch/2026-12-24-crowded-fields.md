---
date: 2026-12-24
kind: rubin-watch-linker
windows: [2026-04-15..2026-07-14, 2026-10-30..2026-12-22]
tiles: 188
candidates: 0
chance_alignments: 0
---

# Linker fix for crowded fields, and both windows searched again

**Result: 0 candidates in 188 tiles (81 spring, 107 autumn)**, and 0 chance
alignments with the Earth reversed (`--null`).

## What was wrong

The linker joined detections into connected components. In crowded tiles,
unrelated detections chained onto a real body and the mixed group failed the
fit. Most of the crowd is fixed sources: 58–85% of detections in the crowded
autumn tiles lie within 1″ of another at least 10 days away.

## What changed

- Fixed sources are dropped before linking.
- Detections are grouped along single tracks, not by proximity.
- Detections without positive flux are dropped.
- A fit may land outside 300–1000 AU, and is then rejected.
- A candidate must show up in ≥ 30% of the visits expected to see it.

The flux and distance rules came from the first rerun, which gave two
candidates in spring tile 518. Neither could be real: five of their seven
detections had negative flux, and both fits sat at the 300 AU limit.

## Recovery of the same injected bodies, before and after

Only tiles where both versions finished are compared.

| window | detections | before | after |
|---|---|---|---|
| spring (47 tiles) | 3–10 | 694 / 1035 | 720 / 1035 |
| spring | ≥ 11 | 644 / 726 (89%) | 668 / 726 (92%) |
| autumn (36 tiles) | 3–10 | 210 / 545 | 234 / 545 |
| autumn | ≥ 11 | 491 / 592 (83%) | 576 / 592 (97%) |

Tiles 0349 and 0381 in autumn, which the earlier report called unsearched,
now recover 10/10 each. Tile 0403 went from 17/40 to 38/40, and 0564 from
19/40 to 40/40.

## Limits

- Injections use the same depth model as the visibility check, and no chip
  gaps or blends, so real recovery is somewhat lower.
- Sky with visits on fewer than three nights is still not searched. That is
  now the main limit: 69 of the 107 autumn tiles have detections on fewer.
- A body that crosses a tile's edge is split between tiles.
