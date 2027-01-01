# Super-Earths: resolution and distinct-body stirring

Source: [Kenyon & Bromley (2015), arXiv:1501.05659v2](https://arxiv.org/html/1501.05659v2), §3.1, §3.3, §4.1.1–4.1.2 and Appendix A.2. The paper uses mass-bin ratio δ = 2^(1/4), while the previous film ran δ = 2. Both are single-annulus coagulation models; our implementation is not Orchestra and does not reproduce its successful super-Earth formation.

## Verified implementation error

The same-bin velocity coefficients used N partner bodies per target, including the target itself. They now use max(N−1, 0) for viscous stirring, dynamical friction and collisional damping. Cross-bin coefficients are unchanged; the collision-event counts already excluded self-pairs. This is a combinatorial correction, with no fitted multiplier.

A single 1000 km body initialized at e = 0.0001, i = 0.00005 previously evolved to e = 0.0061778028 and i = 0.0026048813 in 1 Gyr even with no other bodies. It now preserves both. A separate two-body test checks that real same-bin interactions remain active.

## Controlled first 60 Myr

`cargo run --release -p p9-2015-super-earths --example resolution_audit -- OUT after` runs three mass spacings, three seeds at the paper spacing, and a halved step tolerance. All use 125 AU, 15.79 Earth masses, initial radius 1 cm, b = 9/8, q = 3.5, and six threads. The `before` mode at commit 2976583 plus the same driver recorded the original coefficients. The CSV beside this report retains timings and every summary result. Threshold times are the first saved snapshot reaching the radius, as in `Sim::time_to_reach`, not interpolated crossings.

| mass-bin ratio δ, seed 1 | before: time to 1 km (Myr) | after: time to 1 km (Myr) | after: time to 100 km (Myr) | after: radius at 60 Myr (km) |
|---|---:|---:|---:|---:|
| 2 | 24.593237327 | 24.593237325 | not reached | 56.245 |
| √2 | 22.033205088 | 22.033205088 | 33.0264 | 386.972 |
| 2^(1/4), paper | 19.849642187 | 19.849642190 | 21.5775 | 438.056 |

Digits here identify the numerical change, not physical precision. The
paper-spacing 60 Myr radius was 453.486 km before the fix, versus 438.056 km
after; this 3.4% shift is smaller than the seed and step-tolerance variation.
The paper's 100 km milestone is 200–300 Myr, so matching its bin spacing
exposes rapid runaway after our delayed start rather than closing the gap.

The self-interaction fix barely changes the first 1/10/100 km milestones, because the populations are initially enormous. It can change the later stochastic cascade; removing a real bug does not explain the early growth-time discrepancy.

The film now grades the paper-spacing run against the paper's approximately 3 Myr to 1 km, replacing the coarse-bin 24.593237 Myr with 19.849642 Myr (6.62 times later). **DIFFERS remains**, with the same tolerance. The history is archived using the standard anim-data generator and checksum, so rendering does not rerun the simulation. The old coarse-bin result remains a resolution control in the audit CSV.

The first-runaway timing is much more seed-stable than the subsequent size: seeds 1–3 give 19.45–19.85 Myr to 1 km, but 438–1514 km at 60 Myr. These three seeds do not establish a population distribution or convergence. The paper itself reports ensembles; we do not compare our single-seed final size with its ensemble median as a match.

Halving the step tolerance changes the 1 km time from 19.8496 to 20.0605 Myr (1.1%) but the final size from 438 to 1179 km. Changing step boundaries also changes the stochastic collision draws, so this is not an isolated estimate of deterministic truncation error. It does rule out treating one late-time size as a stable prediction; no tolerance was selected to match the paper. The six post-fix runs took 2.7–50.1 seconds each.

## Remaining model differences

Matching the mass bins does not match the dynamics. The small-body relative eccentricity at a 30 km largest body stays far below the paper's roughly 10. Our Ohtsuki stirring rates, isotropic replacements for the unreprinted Hornung damping integrals, implicit population stepping and omitted inter-annulus long-range oligarch stirring differ from Orchestra. No one of these has been demonstrated to explain the remaining timing gap. The paper-scale 1–3 Gyr super-Earth suite has not been run or reproduced here; the longer regression runs below retain coarse δ = 2 and are not promoted to paper-resolution results.

## Current coarse-bin 10 Gyr regressions

These reruns use the corrected coefficients, δ = 2, seed 1 and one thread,
with no changes to the historical assertion windows. The before column is
**historical documentation**, not a newly controlled pre-fix 10 Gyr rerun;
only the 60 Myr audit above has fresh matched before/after runs. Stochastic
rounding can amplify small coefficient changes, so historical differences
must not be attributed quantitatively to one physical mechanism.

| case | historical final radius km | current final radius km | current mass lost | paper comparison |
|---|---:|---:|---:|---|
| fiducial, b=9/8, q=3.5 | 4470 | 5389 | 84.1% | **above** the 3000–4500 km range; never reaches one Earth mass |
| b=1 | 3330 | 3454 | 91.3% | 35.9% smaller than current fiducial, versus paper 10–15% |
| q=4.5 | 6760 | 7119 | 69.7% | below paper median 9000–12000 km; 0.380 Earth masses, never reaches one Earth mass |
| initial radius 1 km | 2930 | 2922 | 67.4% | below paper median 6900 km and its >90% mass loss |
| initial radius 100 km | 327 | 327 | 0.0% | below paper 500 km |
| initial radius 1000 km | 2350 | 2354 | 0.0% | above paper 1500 km |
| 250 AU ring | 5200 | 4514 | 89.5% | never reaches one Earth mass; see milestone distinction below |

Passing the old regression tolerances is not evidence of agreement with the
paper. In particular the fiducial's 25% regression allowance accepts its
current radius, which is nevertheless outside the paper's stated range.

The 250 AU ring reaches 100/1000 km in 1.308/4.474 Gyr, compared with
0.08819/0.3447 Gyr at 125 AU (ratios 14.83/12.98). These **do not test** the
paper's approximately threefold *super-Earth formation time*: neither of
our rings forms an Earth-mass body. The old comments conflated these
milestones and are corrected. The model's simple Σ Ω collision-rate scaling
is not a derivation of the full nonlinear formation-time scaling.

All seven ignored regression tests passed with their original assertions,
in 1724 seconds total. Individual runs took 0–522 seconds; the corrected
paper-spacing 60 Myr test took 38 seconds on four threads. None of the
coarse 10 Gyr runs reached one Earth mass. The complete output is preserved
in [super-earths-long-tests.txt](super-earths-long-tests.txt). Reproduce with:

```sh
cargo test --release -p p9-2015-super-earths --test coagulation -- --ignored --nocapture --test-threads=1
```

Validation also passed 26 active crate tests (including distinct one/two-body
regressions), archive generation/checksum verification, 23 anim-data tests,
strict Clippy, workspace formatting and 25 Python tests. Both 12-frame film
sheets were inspected: SuperEarths2015 (33.0 s) and its Adds beat (14.9 s).
The merged-tree ledger remains **38 match / 29 differ / 52 uncompared**.

## Explicit fiducial miss assertion

The follow-up `fiducial_125au_regression_and_paper_miss` test removes the
misleading expanded 3000–5600 km paper window. It pins our own fixed-seed
radius to 5389 km within 0.1%, then separately requires it to exceed the
paper's actual 4500 km upper endpoint. This is a numerical regression plus
an explicit recorded miss, not a statistical interval or a claimed paper
match. The renamed test was rerun and passed in 226 seconds; the numerical
output and film verdict are unchanged.
