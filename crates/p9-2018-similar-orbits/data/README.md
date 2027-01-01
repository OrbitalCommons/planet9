# Similar-orbits covariance and control audit

## Actual new input

The [DES Y4 catalogue, Table 2](https://arxiv.org/html/1909.01478v2), supplies barycentric ICRS states at epoch 2016.0 and their full 6x6 covariance, with positions in AU and velocities in AU/year. Its [FITS ancillary file](https://arxiv.org/src/1909.01478v2/anc/destno_main.fits) contains **2016 QV89 only** from this triplet; 2013 UH15 and 2016 QU89 are absent. `qv89-des-y4.json` preserves that row and the original SHA-256. `refresh.py` verifies the download and extracts it deterministically. No missing covariance is synthesized, and this later fit is not substituted for the original experiment.

Correlated Cartesian clones are drawn with the covariance's Cholesky factor, rotated with core's J2000 frame transform and converted with its canonical Cartesian-to-elements function. Barycentric GM is independently summed from core's Sun and planetary GMs, not inferred from the catalogue's printed semi-major axis. The nominal a=171.61433996 AU agrees with the catalogue's 171.61434768 AU to 8e-6 AU. The inclination differs by 1.10e-5 degrees because the catalogue implies a 23.43928-degree obliquity while the core uses the SPICE J2000 frame. A 100,000-clone check recovers all three published marginal widths within 2% Monte Carlo tolerance. This is a data/units check, not the paper's headline result.

## What the metric can and cannot depend on

[Khain et al. (2018), Section 3.2](https://arxiv.org/html/1810.10084v1) averages the metric over 125,000 distinct clone combinations. The paper does not state a pool of 50 clones per object. We test 50^3 as an explicitly labelled finite-pool variant, keeping the old independent-draw calculation as the primary comparison.

Equation 1 is additive over object pairs and individual elements. Its expectation is therefore a sum of expectations depending only on the one-element marginal distributions of each object. For independent objects, changing within-object a/e/i correlations while keeping those marginals fixed cannot change the mean metric. The finite Cartesian-product average has the same exact invariance. Tests compare an explicit triple sum with the reduced pair sum, then permute eccentricities within each clone set: the mean stays unchanged. Nonlinear state-to-element conversion can change marginal shapes; it is evaluated with the real QV89 covariance rather than assumed away.

Thus the previous attribution of the full-metric miss to missing cross-element covariance was not established. The other original fits, their common-epoch propagation and the exact control population remain unavailable. They are missing inputs, not a demonstrated explanation of the entire gap.

## Computed results, without tuning

Fractions below are probabilities, expressed as percentages. Controls use 2.5 million triplets with seed 2. The finite clone pool uses seed 1. The selected-population diagnostic uses 50,000 independent orbits, seed 7, then distinct-index triplets.

| recipe | full a/e/i metric | a-only metric |
|---|---:|---:|
| published | 0.9096% | 0.01% |
| retained independent-Gaussian baseline | 1.08904% | 0.03568% |
| finite 50^3 clone pool | 1.0888% | 0.02948% |
| same pool with QV89's later Cartesian covariance | 1.08908% | 0.03008% |
| finite pool, cited dlFM perigee/declination selection | 0.70244% | 0.034% |

The last row calls the existing binary-stripping crate's perigee solver and published population constants. That cited generator includes a geocentric distance cut and an absolute declination cut at perigee; Khain's population description does not unambiguously say whether that selected set or the initial uniform set was used. This row is a sensitivity diagnostic, not a replacement chosen for agreement. Its smaller probability does not reproduce the target either.

The baseline remains **DIFFERS**, with no numerical promotion. The full-metric covariance substitution barely changes the answer. The a-only result has greater finite-clone sensitivity: 20 independent 50-clone pools give thresholds from 0.000677 to 0.001525, while their full-metric thresholds span only 0.548043–0.548902. No seed was selected to approach a paper value. The cause of the headline miss is now explicitly UNTRACED rather than blamed on missing covariance alone.

Run `cargo run --release -p p9-2018-similar-orbits --example audit` with a per-worktree CARGO_TARGET_DIR to regenerate every table entry and the 20-pool threshold diagnostic. Long-term Mercury6 survival/resonance calculations and the historic MPC control catalogues remain outside this computation; no current catalogue is passed off as the 2018 sample.
