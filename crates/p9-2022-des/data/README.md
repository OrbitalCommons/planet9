# Observed DES inputs

Belyakov, Bernardinelli & Brown (2022), arXiv:2203.07642, sections 2–3,
uses the public DESTNOSIM Y6 exposure efficiencies and recovery criteria.
The primary reproduction uses these inputs, not its predecessor's fitted
0.255 nightly usability factor or its footprint rectangles.

Source repository: https://github.com/bernardinelli/DESTNOSIM
Pinned revision: e01395db3b8c9c8577f008c9d9eb3ac499d0cbba.
Original metadata files: data/y6a1c.exposures.positions.fits and
 data/y6a1c.ccdcorners.fits.gz, fetched through media.githubusercontent.com.
The exposure table was last updated in August 2022. Every original column
(including positions, dates, observer vectors and c/k/m50) is byte-for-byte
equal in value to the October 2021 file at fbe2f0ad7518b22b0a67b2f0ac1612e055a1c623;
the later file adds velocity, which is not used. CCD corners have not changed
since October 2021. Recovery cuts follow the pre-paper library revision
13e8c80ad779c57f3dff346e6c3419078e6b5d84 (2021-10-19).

Run python3 refresh.py with numpy, astropy and requests. It downloads the
14 MB exposure metadata in memory and streams the 348 MB compressed CCD
metadata; neither raw input is archived. The derived files are:

- exposures.bin: 63,853 griz exposures, 73 bytes each (4.66 MB). Each record
  is little-endian u32 exposure ID; six f64 values (mid-exposure MJD TDB,
  equatorial J2000 pointing RA/Dec degrees, heliocentric ICRS observatory
  x/y/z in AU); three f32 values (m50, k, c); u64 CCD-presence bitmask;
  u8 band index in griz. Original Y-band entries are excluded as in the paper.
- camera.json: mean four-corner TAN polygons for each CCD, derived from all
  supplied exposure corner positions. Presence is retained per exposure,
  but the polygon itself is averaged. Coordinate RMS over the original
  polygons is 1.898 arcsec median and 4.935 arcsec maximum. This geometric
  approximation is explicit; no edge or area is tuned to recovery.

The observer vectors supplied in the FITS table are barycentric ICRS:
comparison with the first exposure's ERFA Earth position differs by 6,377 km
(one terrestrial radius), while treating them as heliocentric incurs a
378,860 km error. The refresh script subtracts astropy/ERFA's barycentric
Sun position and converts UTC exposure times to TDB before storing them.
Rust uses the core light-time solution with zero aberration velocity,
matching catalogue-calibrated astrometric ICRS coordinates. Planet motion
is Keplerian; full giant-planet perturbations are not simulated here.

The original correlated 100,000-orbit inputs live in p9-core/data/bb21.
Only orbital/physical fields and the earlier ZTF outcome are retained;
DES outcome flags are excluded from model inputs and stored in a separate
100 KB held-out validation file. Conditional additional exclusion uses
published ZTF as a prior, without claiming a new ZTF reproduction.

Photometry follows equation 1 and DESTNOSIM magnitude_physical: solar
g magnitude -26.52, denominator 9e16 km², radius/albedo from the input
population, and fiducial g-r/g-i/g-z = 0.44/0.53/0.55. Each exposure applies
its own fitted logit, clipped to [0,1], then the independent 0.95529
transient efficiency (the paper rounds this to 95.5%). A few fitted c
values exceed one; clipping before the transient cut matches comparing
that logit directly with a uniform random draw.

Operational conventions are important:

- Initial field radius is 1.1 degrees, as in createObservationsSpacerocks.
  Objects crossing the field may fall in chip gaps. Seed-independent counts
  are 11,694 field crossers and 11,487 CCD crossers, versus paper 11,709.
- Unique groups use the pre-paper simulator's 0.1-day separation (the
  source calls them nights). An August 2022 change to 0.4 days gives
  10,179 instead of 10,184 recoveries for identical seed-2022 draws. ARCCUT drops an
  entire endpoint night (0.7 days), despite prose about one detection.
- The simulator's find_triplet_time updates its two best gaps only when
  both improve together. This greedy rule is stricter than existence of
  any triple with both gaps below 90 days. We implement and expose this
  policy, with a test demonstrating the difference. Literal existence
  would recover 10,433 rather than 10,184 for seed 2022.
- At least seven nights and ARCCUT >=180 days are required. Recovery is a
  simulation of the paper's criteria, not an actual image/orbit-linking run.

Published / computed (seed 2022): recovery count 10,187 / 10,184; conditional
recovery 87.0% / 87.0874%; additional exclusions 5,032 / 5,043. Seeds
2022–2026 span 10,183–10,211 recoveries and 5,028–5,053 unique exclusions.
The original seed is not printed. Remaining small differences, including
15 missing field crossers, are retained. No parameter is fitted to them.
The old calibrated APIs remain explicitly labelled legacy for other survey
forecasts pending their own updates; this paper's export uses observed.rs.

## Held-out object validation

Run cargo run --release -p p9-2022-des --example validate_recovery -- 2022.
The executable generates predictions before reading the separate reference
labels; the simulation library cannot consult them. Source and derived-data
checksums are in p9-core/data/bb21/source.json. The complete small result,
including sample disagreement row IDs, is in validation_seed2022.json.

| Seed 2022 prediction | Author detected | Author missed |
|---|---:|---:|
| Detected | 9,872 | 312 |
| Missed | 315 | 89,501 |

Among additional detections beyond the published ZTF prior, the corresponding
TP/FP/FN/TN counts are 4,851 / 192 / 182 / 94,775. All author detections
intersect our fields and CCDs. The archive has 5,033 DES-only labels, one more
than the 5,032 printed in the paper; the ledger retains the paper's value.

Totals alone hide 627 differing object labels. Comparing model seed 2022
with model seed 2023 produces 448 different labels (TP/FP/FN/TN = 9,964 /
220 / 228 / 89,588). Random draws therefore cause substantial object-level
variation, but this is not proof that all 627 differences are stochastic.
The remaining per-object discrepancies are retained and not used to tune
parameters or promote the authors' flags into our model outputs.

## Shared configurable exposure replay

`observations_for_orbit` accepts a heliocentric orbit epoch, absolute g magnitude
and four g-minus-band offsets. It uses this same camera, exposure index and
probability code; the BB21 entry point binds its original physical-photometry
model. The seed-2022 10,184-recovery regression remains unchanged.
`recoverable_at_distance` adds Y6's 60-day near-TNO triplet gaps (distance at
most 50 AU); the distant Planet Nine API retains its original 90-day cut.
The full-catalogue consumer documents its discovery-distance convention.
