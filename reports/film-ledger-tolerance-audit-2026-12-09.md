# Film ledger tolerance audit — 2026-12-09

**Historical scope:** the 76 entries and 28 / 22 / 26 tally below describe
that audit, not the expanded film. The 2026-12-31 source inventory has 114
ledger papers, 406 clips, and a 44 match / 35 differ / 35 uncompared tally.
See the [computed inventory](film-inventory-2026-12-31.md). The historical
measurements below are retained rather than relabelled as a fresh audit.

**Status (later the same day):** the proposal below was adopted in d39681e, so the "current rule" section describes the rule before that commit. `animations/p9_manim/ledger.py` `agreement()` now resolves an exported `comparison` first (upper_limit, lower_limit, range give a verdict without a ratio; context_only gives none), then `tolerance_absolute`, then the relative tolerance (default 0.05). Without an explicit tolerance, `sigma` results are compared absolutely at 0.2σ and percentages above 50% are compared on their complement. Three entries carry `tolerance_absolute`: Constraints 2016 (0.005), Clustering 2019 (0.0007) and Orbit 2021 (0.0011, now on the 0.004 tail probability rather than 99.6% confidence). The scorecard tally at adoption was 28 within, 22 outside, 26 not compared.

Proposal only: no result tolerances, comparison objects, rendering code or Rust exports changed here. Audited all 76 YAML entries against the local Rust-generated paper exports, including the corrected resonance/comparison exports from 9132bd6. The lead-owned DES entry was inspected but not edited.

## What the current rule means

The legacy scalar rule is `abs(reproduced / published - 1) <= tolerance`, default 0.05; a missing or zero published value yields no comparison. Explicit tolerances are Holman–Payne 2016 (20%), Linder 2016 (2%) and DES isotropy 2020 (15%). They are relative, not percentage points or native-unit errors.

Thus 99.6% confidence accepts anything within 4.98 percentage points, including our 98.6615%, although the corresponding tail probability changes from 0.004 to 0.013385 (a factor of 3.35). Conversely 0.2% accepts only ±0.01 percentage points: our 0.236% misses. Neither verdict establishes scientific agreement.

There is no unique absolute-tolerance verdict until a numerical threshold and unit are specified. The table audits all probability/fraction rows with a published point or bound; each absolute threshold below is in **percentage points**, applied to unrounded values. M = match, X = miss. These are sensitivity calculations, not proposed scientific acceptance tests. Rows without a published number have no verdict to flip. The other bounded scalars (eccentricity and period ratio) retain a match at each listed threshold, but are not probabilities.

| Entry | Our % | Paper % | Difference (pp) | Relative | Abs 0.5 pp | 1 pp | 2 pp | 5 pp |
|---|---:|---:|---:|:---:|:---:|:---:|:---:|:---:|
| p9-2016-constraints | 68.9000 | 66.7 | 2.2000 | M | X | X | X | M |
| p9-2017-bias | 3.7917 | 1.2 | 2.5917 | X | X | X | X | M |
| p9-2018-wise-search | 82.6352 | 76 | 6.6352 | X | X | X | X | X |
| p9-2019-clustering | 0.2360 | 0.2 | 0.0360 | X | M | M | M | M |
| p9-2020-des-isotropy | 2.7372 | 3 | 0.2628 | M | M | M | M | M |
| p9-2021-oort-cloud | 31.9149 | 67 | 35.0851 | X | X | X | X | X |
| p9-2021-orbit | 98.6615 | 99.6 | 0.9385 | M | X | M | M | M |
| p9-2021-ztf | 52.1243 | 56.4 | 4.2757 | X | X | X | X | M |
| p9-2022-des | 3.2148 | 5 | 1.7852 | X | X | X | M | M |
| p9-2024-panstarrs | 71.9601 | 78 | 6.0399 | X | X | X | X | X |
| p9-2025-ps1-holman | 86.3604 | 75.8 | 10.5604 | X | X | X | X | X |
| p9-2025-stacking | 21.0625 | 18 | 3.0625 | X | X | X | X | M |
| p9-2025-stellar-flybys | 0.4165 | 5 | 4.5835 | X | X | X | X | M |
| p9-2026-flyby-evolution | 10.6605 | 13 | 2.3395 | X | X | X | X | M |

With **0.5 pp**, the changed legacy verdicts are Constraints 2016 (match → miss), Clustering 2019 (miss → match), and Orbit 2021 (match → miss). With **1 pp**, only Constraints 2016 and Clustering 2019 flip. With **2 pp**, Constraints 2016, Clustering 2019 and DES 2022 flip. With **5 pp**, Bias 2017, Clustering 2019, ZTF 2021, DES 2022, Stacking 2025, Stellar Flybys 2025 and Flyby Evolution 2026 change from miss to match. The last two are legacy scalar artifacts: their exported comparisons already specify an upper limit (within = true) and unequal run lengths (within = null). They must not acquire a new scalar verdict. Planet Y also has a context-only comparison and is excluded from the fraction table.

## Proposed rule — do not apply yet

1. Honor the exported `comparison` first: limits and ranges use their mathematical bounds; context-only results have no agreement verdict. A scalar tolerance must never override this.
2. For genuinely comparable point values, require an explicit absolute tolerance in the result's native units and a short rationale. A possible YAML field is `tolerance_absolute`; `0.005` means 0.5 percentage points for a fraction, while `1.0` means one degree for an angle. Preserve the existing relative field during migration and reject ambiguous dual specifications. Do not silently reinterpret it.
3. Derive that tolerance from published uncertainty, numerical uncertainty and stated rounding precision. For Monte Carlo fractions, use a binomial interval (including proper handling of zero events), plus the paper's uncertainty/rounding interval. For angles use wrapped differences. For magnitudes use magnitude differences. Fractions from unequal survey masks, samples or simulation lengths need a context-only comparison until those inputs match.
4. For clustering confidence, compare the tail probability on the same null model and sample, not a percentage near 100. The 2019 export uses 300,000 trials; the 2021 export uses 200,000, but those counts alone do not account for selection-model error. An arbitrary 0.5 pp tolerance would swallow the entire published 2019 probability and must not be used as a significance agreement test.
5. For a film-wide coarse display of coverage or recovered-population fractions, 0.5 pp is a candidate display-resolution threshold, only after checking comparable populations and numerical precision. Label it “within 0.5 percentage points,” not “reproduces the paper.” Prefer explicit differences when no justified tolerance exists.

The Python side would need to check `comparison` before scalar agreement, resolve native-unit absolute tolerances explicitly, and display the comparison rationale. No Python changes are included in this audit.

## Validation

All 76 YAMLs parse, all result keys resolve against the generated paper exports, and all claim/adds strings meet 170/260 characters after the separate prose correction commit. No published numbers or tolerance settings were changed. The table is calculated from full-precision exported values, not rounded text.
