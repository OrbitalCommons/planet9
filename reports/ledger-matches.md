# Audit of the ledger's matching results

Audit baseline: `d8ae263` (origin/main, 2026-12-31), `anim.json` regenerated from that commit. The resolved film ledger has **46 match / 32 differ / 36 uncompared**. This report covers every matching entry. It changes no model, comparison, tolerance or ledger file. The differing entries are in [ledger-differs.md](ledger-differs.md).

The question asked of each match: is the reproduced number something our model independently computes that the paper also had to compute? Each entry was traced from its ledger key through `crates/p9-anim-data/src/papers/<crate>.rs` into the code that produces the number.

| Class | Count | Meaning |
|---|---:|---|
| COMPUTED | 16 | Our model computes it from physics or data inputs |
| ARITHMETIC | 20 | Direct evaluation of the paper's formula, or arithmetic on numbers the paper prints (8 are the paper's actual result, 12 are side numbers) |
| LOOSE | 7 | Computed, but the match needs a tolerance at least twice the 5% default, a one-sided bound, or a grid coarser than the tolerance |
| CALIBRATED | 2 | A free constant was set from the paper's own result |
| HARD-CODED | 1 | The reproduced value is a literal |
| UNCLEAR | 0 | |

By this audit, 24 of the 46 matches (16 COMPUTED and the 8 ARITHMETIC entries that are the paper's own result) are reproductions in the intended sense, and five of those 16 carry caveats listed at the end. The other 22 are listed under "Entries I would not count as an independent match".

## Conventions

- An entry gets one class. Where two apply, the more disqualifying one is used and the other is noted (for example, an ARITHMETIC entry that also needs a wide tolerance stays ARITHMETIC).
- COMPUTED versus ARITHMETIC: a numerical procedure (integration, Monte Carlo, a fit, a root solve on a model with its own physics, a spectrum) is COMPUTED even if every input comes from the paper. Direct evaluation of a printed closed form, a unit conversion, or a subtraction of printed values is ARITHMETIC.
- "Tolerance used" is what `ledger.agreement` applied: the default is 5% relative, 0.2 absolute for `sigma` results.
- Relative tolerance is weak on magnitudes and angles: 5% of a 22nd-magnitude depth is 1.1 mag. This is noted where it matters.

## What was verified and what was inferred

Verified by reading code: for 42 entries, the function that produces the number, in the paper crate or in the export module where the export does the computation itself. Verified by reading the regenerated `anim.json`: every "ours" value, ratio and status below.

Read only in part (4 entries): `p9-2019-clustering` (bias weight read, Monte Carlo loop body not), `p9-2025-clustering` (the von Mises fit read, `run_pipeline` not; the baseline export kept all 10 objects; the corrected Brown reference now keeps 9 and rejects FE72), `p9-2025-perturbation` (overlap solver, width formula and overlap parameter read, the four chain builders not), `p9-2026-pulsar-accelerometer` (the export and the reach conversion read; the ensemble body was not read and the archived million-draw run was not regenerated). Shared `p9-core` numerics (Gauss-averaged rates, the ring Hamiltonian, the integrators) were not read for any entry.

Inferred, not established:

- That the 5000 deg² DES box table was shaped to its target area (`p9-2021-des-catalog`). The code documents that the area matches the declared footprint; it does not say the boxes were adjusted to make it so.
- Whether 41.4 AU is printed in Batygin, Mardling & Nesvorný (2021) or is our own evaluation of their formula (`p9-2021-stability`). The crate's test comment reads as the latter. No paper text was consulted in this audit; "the paper prints" below means the crate's `published` constants and doc comments say so.
- Whether the three constants of the 2019 survey-bias weight (0.85, 20°, 0.2) were tuned. Their provenance is not recorded. The uniform null gives 0.0021, so the match does not depend on them.

## All matching entries

| Class | Crate | Ours vs paper | Tolerance used | Evidence |
|---|---|---|---|---|
| COMPUTED | `p9-2016-evidence` | 3.95σ vs 3.8σ | 0.2σ absolute (sigma default) | Seeded Monte Carlo of the joint perihelion and pole clustering of the six catalogue objects against uniform angles. [crates/p9-2016-evidence/src/kbo_elements.rs:196](../crates/p9-2016-evidence/src/kbo_elements.rs#L196) |
| COMPUTED | `p9-2016-linder-evolution` | V = 21.89 vs 21.7 | 2% relative (0.43 mag) | Reflected-light magnitude from the workspace's Neptune-anchored mass-radius law and albedo, not the paper's evolution grid; 0.19 mag apart. [crates/p9-2016-linder-evolution/src/lib.rs:49](../crates/p9-2016-linder-evolution/src/lib.rs#L49) |
| COMPUTED | `p9-2016-resonance-prediction` | 657.7 vs 665 AU | default 5% | Scan of 400 to 900 AU for the semi-major axis minimising the N/1, N/2 period-ratio residual of four catalogue ETNOs. [crates/p9-2016-resonance-prediction/src/prediction.rs:183](../crates/p9-2016-resonance-prediction/src/prediction.rs#L183) |
| COMPUTED | `p9-2016-commensurabilities` | Baseline 3 vs 3; now 2 vs 3 (DIFFERS) | default 5% | 30 Myr hybrid N-body run of the six objects, one clone each; unstable means a semi-major-axis excursion above 5%. Those baseline excursions used reference elements. The paper Table 1 elements move VN112 from 14.19% to 4.91%, below the unchanged 5% gate; the corrected count is two, a miss. [Canonical reduced integration](../crates/p9-2016-commensurabilities/src/integration.rs). The fixed [sensitivity audit](numerics/commensurabilities/README.md) gives counts 2–4 as duration/step/phase change; no tuned setting is promoted to MATCH. |
| COMPUTED | `p9-2016-obliquity-gomes` | e = 0.804 vs 0.80 | default 5% | Two-wire precession model solved for the eccentricity that gives a 5.9° tilt in 4.5 Gyr; the 600 AU case also agrees (0.711 vs 0.71). [crates/p9-anim-data/src/papers/p9_2016_obliquity_gomes.rs:65](../crates/p9-anim-data/src/papers/p9_2016_obliquity_gomes.rs#L65) |
| COMPUTED | `p9-2017-dynamics` | 0.10 vs 0.10 | default 5% | Overlap scan along the N/1 chain; see caveats. [crates/p9-2017-dynamics/src/resonance.rs:227](../crates/p9-2017-dynamics/src/resonance.rs#L227) |
| COMPUTED | `p9-2020-hierarchical-triples` | 0.8179 vs 0.818 | 0.003 absolute | Maximum eccentricity from a numerically ring-averaged Hamiltonian and a root solve; all five Fig. 7 points agree to 0.0005. [crates/p9-2020-hierarchical-triples/src/emax.rs:108](../crates/p9-2020-hierarchical-triples/src/emax.rs#L108) |
| COMPUTED | `p9-2022-solar-barycentre` | 11.87 vs 11.9 yr | default 5% | Periodogram peak of the Sun-to-barycentre distance built from the paper's Table 1 circular ephemerides; the no-planet case also agrees (19.85 vs 19.8 yr). All inputs are the paper's. [crates/p9-2022-solar-barycentre/src/lib.rs:60](../crates/p9-2022-solar-barycentre/src/lib.rs#L60) |
| COMPUTED | `p9-2024-primordial-alignment` | 4.556 vs 4.5 Gyr | default 5% | Look-back scan over 0 to 5 Gyr for the tightest alignment of three sednoids under computed giant-planet apsidal precession rates. The same scan gives a primordial longitude of 255° against the published 200°, which the ledger does not grade. [crates/p9-2024-primordial-alignment/src/convergence.rs:138](../crates/p9-2024-primordial-alignment/src/convergence.rs#L138) |
| COMPUTED | `p9-2024-neptune-discovery` | 16.29 vs 16.0 mas | 1 mas absolute (6%) | Paired 165-year N-body integrations with and without Pluto, differenced in projected RA. [crates/p9-2024-neptune-discovery/src/lib.rs:67](../crates/p9-2024-neptune-discovery/src/lib.rs#L67) |
| COMPUTED | `p9-2025-clustering` | Baseline 52.3°; now 44.75° vs 50° (context) | default 5% | Von Mises mean of the objects kept by the stability pipeline; see caveats. [crates/p9-anim-data/src/papers/p9_2025_clustering.rs:79](../crates/p9-anim-data/src/papers/p9_2025_clustering.rs#L79) |
| COMPUTED | `p9-2025-perturbation` | 37.9 vs 39.7 AU | default 5% | Bisection for the perihelion where the median overlap parameter of the 1:j to 4:j chains reaches 1, from the crate's own resonance widths. 4.6% low, just inside tolerance; the other exported semi-major axes sit 0.5 to 4 AU below the paper's fit. [crates/p9-anim-data/src/papers/p9_2025_perturbation.rs:70](../crates/p9-anim-data/src/papers/p9_2025_perturbation.rs#L70) |
| COMPUTED | `p9-2026-iorio-precession` | 562.0 vs 560 AU | default 5% | Four Gauss-averaged Saturn rates inverted against the paper's inflated error bounds, minimised over the Brown-Batygin sky band. The second band (546.6 vs about 600 AU) is a recorded miss. [crates/p9-2026-iorio-precession/src/directional.rs:84](../crates/p9-2026-iorio-precession/src/directional.rs#L84) |
| COMPUTED, now WITHIN on a different number | `p9-2026-apsidal-clustering` | Baseline 1.89σ; then 1.76σ vs 1.9σ (context); now `simple_sigma_sct25` 2.80σ vs 2.8σ (Table 1, Simple) | 0.2σ absolute (sigma default) | Was: likelihood-ratio estimator on 10 catalogue objects plus 2, against the paper's 21 plus 4; see caveats. Now: the paper's Sect. 6 simple method on its own 21 SCT25 objects (from the Siraj et al. 2025a table). The headline 2.7σ → 1.9σ conditional likelihood is not reproduced. [crates/p9-anim-data/src/papers/p9_2026_apsidal_clustering.rs:51](../crates/p9-anim-data/src/papers/p9_2026_apsidal_clustering.rs#L51) |
| COMPUTED | `p9-2026-cluster-inclinations` | 12.0° vs 12.0° | default 5% | Debiased Kuiper-statistic width fit to the catalogue sample on a 1° grid. [crates/p9-2026-cluster-inclinations/src/debias.rs:193](../crates/p9-2026-cluster-inclinations/src/debias.rs#L193) |
| COMPUTED | `p9-2026-pulsar-accelerometer` | 0.3909 vs 0.391 pc (0.3912 since the full-chain redraw) | 3% relative | Reach converted from an acceleration limit read out of an archived million-draw run; see caveats. [crates/p9-anim-data/src/papers/p9_2026_pulsar_accelerometer.rs:9](../crates/p9-anim-data/src/papers/p9_2026_pulsar_accelerometer.rs#L9) |
| ARITHMETIC | `p9-2015-periodic-extinctions` | 27.48 vs 27.0 Myr | 3% relative | Paper's Eqs. 6-7 evaluated at its own a = 108 AU, e = 0.5, i = 25°. The quadrupole sum is computed from the workspace's giant-planet states, not the paper's rounded 0.116. **Paper's result** (the period-to-orbit relation, run in the reverse direction). [crates/p9-2015-periodic-extinctions/src/lib.rs:32](../crates/p9-2015-periodic-extinctions/src/lib.rs#L32) |
| ARITHMETIC | `p9-2016-obliquity-lai` | 87.75 vs 87.5 Gyr | default 5% | Lai's Eqs. 2 and 5 summed over eight planets with independently sourced masses and semi-major axes. **Paper's result**: the paper is analytic and this is its printed coefficient. [crates/p9-2016-obliquity-lai/src/precession.rs:111](../crates/p9-2016-obliquity-lai/src/precession.rs#L111) |
| ARITHMETIC | `p9-2020-brute-force` | 7.41e-9 vs 7e-9 rad | 5e-10 absolute (7%) | 2GM/(bv²) at the paper's 5 Earth masses, 40 AU, 0.001c. **Paper's result** (its Eq. 5 estimate). [crates/p9-2020-brute-force/src/lib.rs:13](../crates/p9-2020-brute-force/src/lib.rs#L13) |
| ARITHMETIC | `p9-2020-solar-sail-precursor` | 4.40 vs 4.3 yr | default 5% | Closed-form radial travel time for a 0.5 mm aerographite shell from the solar luminosity and material density. **Paper's result**; the paper integrates the same equation of motion by Euler steps. [crates/p9-2020-solar-sail-precursor/src/lib.rs:218](../crates/p9-2020-solar-sail-precursor/src/lib.rs#L218) |
| COMPUTED, now OUTSIDE (#495; was ARITHMETIC) | `p9-2021-stability` | `d_measured_q35` 1.46e-3 vs formula 4.59e-4 AU²/yr (a = 500 AU, q = 35 AU) | formula value tested against our 95% bootstrap interval, 1.37e-3 to 1.55e-3: outside, 3.2x | 300-particle, 1 Myr circular planar Sun + Neptune N-body run (archived), against the paper's D_a formula (Sect. 3.5). The one-orbit kick is reproduced as context (2.06 AU, 95% 1.80-2.36, against 2.32 AU). This row formerly cited our evaluation of Eq. 15, q_crit = 41.46 AU, which the paper does not print. [crates/p9-anim-data/src/papers/p9_2021_stability.rs](../crates/p9-anim-data/src/papers/p9_2021_stability.rs) |
| ARITHMETIC | `p9-2022-mirror-planet` | 26.59 vs 26.5 mag | 0.3 mag absolute | Paper's Eqs. 8-18 evaluated over its own mass, fraction and temperature grid; the brightest value is taken. **Paper's result** (Fig. 1 bright edge, read from the figure). [crates/p9-2022-mirror-planet/src/lib.rs:62](../crates/p9-2022-mirror-planet/src/lib.rs#L62) |
| ARITHMETIC | `p9-2023-dark-satellites` | 2.13e-6 vs 2e-6 Jy | 10% relative | Paper's tidal heating, equilibrium temperature and blackbody flux at its fiducial satellite. **Paper's result**, quoted to one significant figure. [crates/p9-2023-dark-satellites/src/tides.rs:70](../crates/p9-2023-dark-satellites/src/tides.rs#L70) |
| ARITHMETIC | `p9-2023-axion-star` | 61 530 vs 61 400 km | 1% relative | Paper's scaling relations (its coefficients) solved for a 5 Earth-mass star, then its radius relation. **Paper's result**. [crates/p9-2023-axion-star/src/lib.rs:45](../crates/p9-2023-axion-star/src/lib.rs#L45) |
| ARITHMETIC | `p9-2016-sheppard-etnos` | 173.8° vs 180° | default 5% | Tabulated longitude of perihelion of 2013 FT28 minus the circular mean of the six earlier objects. Side number; "180°" is the paper's description of anti-alignment. [crates/p9-anim-data/src/papers/p9_2016_sheppard_etnos.rs:62](../crates/p9-anim-data/src/papers/p9_2016_sheppard_etnos.rs#L62) |
| ARITHMETIC | `p9-2016-wise-coadd` | 800.9 vs 800 AU | default 5% | The paper's W1 = 16.1 at 622 AU scaled by inverse square to the coadd depth, where the frame count is itself solved from the published depth 16.66. Side number. [crates/p9-anim-data/src/papers/p9_2016_wise_coadd.rs:45](../crates/p9-anim-data/src/papers/p9_2016_wise_coadd.rs#L45) |
| ARITHMETIC | `p9-2019-tess-yield` | I = 21.99 vs 22.0 | default 5% (1.1 mag) | 18.1 + 1.25 log10(1300). The paper quotes "I ~ 18" per frame; 18.1 is the value that lands on 22.0 (18.0 gives 21.89). Side number. [crates/p9-2019-tess-yield/src/tess.rs:55](../crates/p9-2019-tess-yield/src/tess.rs#L55) |
| ARITHMETIC | `p9-2021-act-mm` | 5.27 vs 5.3 mJy | default 5% | Planck flux from the radius and temperature printed in the paper's Table 1, against the flux printed in the same row. Side number. [crates/p9-2021-act-mm/src/fortney.rs:73](../crates/p9-2021-act-mm/src/fortney.rs#L73) |
| ARITHMETIC | `p9-2023-small-spacecraft` | 1.23e-8 vs 1e-8 rad | 25% relative | 2μ/(ρv²) at the paper's fiducials, 23% above its one-significant-figure estimate. Side number. [crates/p9-2023-small-spacecraft/src/orders.rs:36](../crates/p9-2023-small-spacecraft/src/orders.rs#L36) |
| ARITHMETIC | `p9-2024-neptune-crossing` | 5.10σ vs 5.0σ | 0.2σ absolute (sigma default) | The paper's own ζ = −16.5 expressed in standard deviations of the analytic null (the sum of 17 log-uniform draws). Our simulation's own ζ for the Planet-Nine-free model is −255, or 138σ. Side number. [crates/p9-anim-data/src/papers/p9_2024_neptune_crossing.rs:108](../crates/p9-anim-data/src/papers/p9_2024_neptune_crossing.rs#L108) |
| ARITHMETIC | `p9-2025-iras-akari` | 47.4586 vs 47.4586 arcmin | default 5% | Great-circle separation of the two printed catalogue positions. The ledger's six-figure `published` equals our output; the crate's tests quote the paper as 47.46. Side number. [crates/p9-2025-iras-akari/src/orbital_constraints.rs:137](../crates/p9-2025-iras-akari/src/orbital_constraints.rs#L137) |
| ARITHMETIC | `p9-2025-akari-refutation` | 22.92 vs 22.9 arcmin | 0.05 absolute | 2/d radians at the printed 300 AU. Side number. [crates/p9-2025-akari-refutation/src/expected_motion.rs:39](../crates/p9-2025-akari-refutation/src/expected_motion.rs#L39) |
| ARITHMETIC | `p9-2025-russell-albedo` | H = −6.17 vs −6.1 | default 5% | Absolute magnitude from the paper's printed radius 2.6 Earth radii and albedo 0.47. Side number; the paper's result is that radius and albedo. Since replaced as the ledger's number by the Sect. 5b albedo power law refitted to Mallama et al.'s giant-planet albedos, 0.3326 vs 0.333, context only as the paper's arithmetic re-run (see ledger-uncompared.md, "Reviewed, staying context-only"). [crates/p9-2025-russell-albedo/src/photometry.rs:33](../crates/p9-2025-russell-albedo/src/photometry.rs#L33) |
| ARITHMETIC | `p9-2026-alpha-slope` | −4.03 vs −4.0 | default 5% | A power-law fit to a reflected-light curve generated by the workspace's own inverse-fourth-power law. Side number; the fit recovers what was put in. [crates/p9-anim-data/src/papers/p9_2026_alpha_slope.rs:67](../crates/p9-anim-data/src/papers/p9_2026_alpha_slope.rs#L67) |
| ARITHMETIC | `p9-2026-stellar-companions` | 38.3 vs 38 Earth masses | default 5% | The paper's Eq. 29 constant times 1000³, converted to Earth masses. Side number. [crates/p9-2026-stellar-companions/src/envelope.rs:31](../crates/p9-2026-stellar-companions/src/envelope.rs#L31) |
| ARITHMETIC | `p9-2026-pulsar-orbit` | 8.91e-20 vs 8.9e-20 Hz | 1% relative | GM/(r²c) for 15 Earth masses at 100 AU. Side number; the paper's method is the acceleration-jerk-snap inversion. [crates/p9-2026-pulsar-orbit/src/lib.rs:80](../crates/p9-2026-pulsar-orbit/src/lib.rs#L80) |
| LOOSE | `p9-2016-holman-payne` | RA 47.2° vs 40° | 20% relative; ratio 1.18 | Minimum of a post-fit range-residual proxy. The scan is restricted to the half of the orbit containing the published window, so part of the agreement is built in. The sky offset from the published position is 7.5°. [crates/p9-2016-cassini-ranging/src/perturbation.rs:274](../crates/p9-2016-cassini-ranging/src/perturbation.rs#L274) |
| LOOSE | `p9-2019-clustering` | 0.236% vs 0.2% | 0.0007 absolute (35%); ratio 1.18 | 300 000-draw Monte Carlo with a hand-set survey-bias weight. The tolerance is the paper's one-digit rounding plus two Monte Carlo standard errors. [crates/p9-2019-clustering/src/clustering_analysis.rs:94](../crates/p9-2019-clustering/src/clustering_analysis.rs#L94) |
| LOOSE | `p9-2019-review` | 250 vs 250 AU | default 5%, on a 25 AU grid | The first grid point at which the anti-aligned secular island exists. The grid step is 10% of the answer, so the true onset lies anywhere in 225 to 250 AU and the exact agreement is a grid coincidence. [crates/p9-2019-review/src/parameter_survey.rs:229](../crates/p9-2019-review/src/parameter_survey.rs#L229) |
| LOOSE | `p9-2020-des-isotropy` | 0.0274 vs 0.03 | 15% relative; ratio 0.912 | Smallest of twelve selection-aware Monte Carlo p-values under the DES box footprint. [crates/p9-2020-des-isotropy/src/selection.rs:114](../crates/p9-2020-des-isotropy/src/selection.rs#L114) |
| LOOSE | `p9-2020-hd106906-motion` | 1.31 vs 1.2 km/s | 0.2 km/s absolute (17%); ratio 1.094 | Weighted linear fit to the paper's four-epoch Table 2 astrometry, against the paper's orbit-fit posterior. The tolerance is the paper's own 1σ. [crates/p9-2020-hd106906-motion/src/lib.rs:45](../crates/p9-2020-hd106906-motion/src/lib.rs#L45) |
| LOOSE | `p9-2026-forced-planes` | 4.39° vs 4.76° | 0.5° absolute (10.5%); ratio 0.922 | Separation between the paper's measured mean plane (an input) and a Laplace plane computed from Laplace-Lagrange secular theory. All seven exported groups are within 0.5°. [crates/p9-2026-forced-planes/src/laplace.rs:174](../crates/p9-2026-forced-planes/src/laplace.rs#L174) |
| LOOSE | `p9-2025-stellar-flybys` | 0.42% vs at most 5% | one-sided upper limit; a factor of 12 inside | Encounter probability times a geometric fraction times a success factor of 0.5, with 10° acceptance bands and round cluster parameters chosen in the crate. Any value below 5% passes. [crates/p9-2025-stellar-flybys/src/lib.rs:77](../crates/p9-2025-stellar-flybys/src/lib.rs#L77) |
| CONTEXT (#495; was CALIBRATED) | `p9-2025-simons-forecast` | `so_table3_reach_5` 993 vs 900 AU | none (context only) | The ledger now shows the reach from the paper's own Table 3 goal noise (280 GHz co-added 1σ 1.8 mJy, 2σ limit), as context: Table 3 is a survey-average depth, while 500 and 900 AU refer to shallow and deep regions whose depths are not printed. The calibrated 4.4 mJy limit (897.8 AU) is no longer graded. [crates/p9-2025-simons-forecast/src/bands.rs](../crates/p9-2025-simons-forecast/src/bands.rs) |
| CALIBRATED | `p9-2021-des-catalog` | 4976 vs 5000 deg² | default 5% | The solid angle of three hand-drawn boxes that stand in for the DES footprint, documented as matching the declared area to better than 1%. Not a quantity the paper derives. [crates/p9-core/src/analysis/surveys.rs:130](../crates/p9-core/src/analysis/surveys.rs#L130) |
| HARD-CODED | `p9-2025-new-discoveries` | 823.6 vs 830 AU | default 5% | The JPL semi-major axis of 2017 OF201 typed into a struct literal and exported unchanged. The same struct records the paper's value as 838 AU and its comment calls 830 a misquote. [crates/p9-2025-new-discoveries/src/discoveries.rs:57](../crates/p9-2025-new-discoveries/src/discoveries.rs#L57) |

## Entries I would not count as an independent match

### CALIBRATED

- `p9-2025-simons-forecast`: make context-only. The flux limit was chosen to give 900 AU, and the shallow limit (14.2 mJy, giving 499.8 AU against the paper's 500) is documented as reproducing the 500 AU floor, so neither reach is a prediction. It becomes a match only if the limits are taken from the paper's sensitivity table.
- `p9-2021-des-catalog`: pick a different headline number. The footprint area is our stand-in's area, not a result. The same export already runs the isotropy tests on the DES extreme objects; use one of those p-values if the paper prints a comparable figure, otherwise make it context-only.

### HARD-CODED

- `p9-2025-new-discoveries`: make context-only, and correct `published` (the crate says the paper gives 838 AU, the ledger says 830). A real headline would be the clustering stress test the crate runs with the two new objects, if the paper prints a number for it.

### LOOSE

- `p9-2016-holman-payne`: make context-only. The scan is confined to the published half of the orbit, the model is the Cassini proxy already classed OURS-REDUCED in the differs report, and 20% of a right ascension is not a meaningful tolerance.
- `p9-2019-review`: keep as match only after the onset is bisected below the 25 AU grid. As exported, 250 is a grid label, not a threshold.
- `p9-2025-stellar-flybys`: make context-only. The estimate is a product of hand-set round factors, and a one-sided limit with a factor of 12 of slack does not test it.
- `p9-2019-clustering`: keep as match. The paper's value has one significant figure, the tolerance is justified in the ledger, and the uniform-null result (0.211%) also agrees.
- `p9-2020-des-isotropy`: keep as match. The paper's 0.03 has one significant figure and ours is 9% below it.
- `p9-2020-hd106906-motion`: keep as match. It is an independent fit of the paper's data and lies inside the paper's own 1σ.
- `p9-2026-forced-planes`: keep as match. The Laplace plane is independently computed and all seven groups agree within the stated 0.5°.

### ARITHMETIC on side numbers

- `p9-2024-neptune-crossing`: pick a different headline number. The honest one is our own ζ for the Planet-Nine-free model, which is 138σ against the paper's 5σ and would be a differing result. Converting the paper's ζ to sigma credits nothing.
- `p9-2026-alpha-slope`: make context-only. The fit recovers the exponent of the law that generated its input.
- `p9-2026-stellar-companions`: make context-only. It is the paper's constant times a distance cubed.
- `p9-2021-act-mm`: pick a different headline number. The paper's result is the search limit; the Table 1 flux is a Planck conversion of two numbers in the same row.
- `p9-2016-wise-coadd`: make context-only. The reach is the paper's anchor magnitude rescaled to the paper's depth, and the frame count is solved from that depth too.
- `p9-2019-tess-yield`: make context-only, or keep it labelled as a check of the paper's stacking arithmetic. A match would need the single-frame depth from a source other than the paper's own "I ~ 18".
- `p9-2025-iras-akari`: pick a different headline number. The implied distance is already exported (`candidate_distance`, 680 AU against the paper's 500 to 700 AU). Also restore `published` to what the paper prints.
- `p9-2025-akari-refutation`: make context-only. It is 2/d at a printed distance.
- `p9-2025-russell-albedo`: make context-only. The paper's result is the radius and albedo, which we take as inputs.
- `p9-2016-sheppard-etnos`: make context-only. It is a difference of tabulated angles against a round descriptive number.
- `p9-2023-small-spacecraft`: make context-only. It is the same two-body formula as `p9-2020-brute-force`, 23% from a one-digit estimate.
- `p9-2026-pulsar-orbit`: make context-only. It is a Newtonian reference amplitude; the crate's real content, the blind orbit inversion, has no published number to grade against.

## COMPUTED entries with caveats

These stay COMPUTED. The first two are not like-for-like comparisons and I would make them context-only; the other three I would keep.

- `p9-2026-apsidal-clustering`: the estimator runs on 12 objects where the paper has 25. Agreement of two significances from different samples is not a reproduction. Make context-only.
- `p9-2025-clustering`: the baseline pipeline kept all 10 objects. Corrected Brown membership yields 9 stable / 1 unstable and a retained mean of 44.75°. Keep context-only: the reduced sample, assumed uncertainties and short integration still do not reproduce the paper's catalogue pipeline.
- `p9-2017-dynamics`: the value is quantised to 1/j, and for the fiducial case it is set by the geometric test "aphelion reaches Planet Nine's perihelion" (true at j = 9, false at j = 10), not by the resonance widths. By that test alone it holds for any shared perihelion between 21.6 and 43.6 AU. The paper quotes a band, 0.1 to 0.15. Keep.
- `p9-2026-pulsar-accelerometer`: the film reads the limit from `data/million-draw.json`; nothing in `make anim-data` recomputes it. Keep, on the strength of the archived run and its ignored regeneration test, neither of which this audit re-ran. Later (2026-12-31) the Galactic-potential draw was replaced by 4,096 models from the full McMillan chain and the ignored test was re-run to produce the archived file (14 s): 0.3912 pc.
- `p9-2022-solar-barycentre`: the 11.87-year peak equals Jupiter's orbital period in the paper's Table 1 (4332 days). It reproduces the paper's mechanical step and nothing more. Keep.

## Actions taken

The recommendations above were applied to the ledger on 2026-12-31, on a base (origin/main at `f4d11b3`) where the tally stood at 48 match / 30 differ / 36 uncompared: two matches more and two differing results fewer than the audit baseline, from the later `p9-2020-tess-shiftstack` and `p9-2018-wise-search` work. Nineteen matches became context-only, none became a differing result, and the tally is now **29 match / 30 differ / 55 uncompared**. No model, crate physics or test expectation changed. The one export change is a bisection of the `p9-2019-review` onset.

A context-only entry still shows both numbers in its Adds beat, in neutral colour with no tick, under a short note saying what the number is.

Three things the audit inferred from crate comments were checked against the papers and came out differently:

- `p9-2025-new-discoveries`: the ledger's 830 AU is right. Table 1 of arXiv:2505.15806v2 gives a = 830.1 ± 0.8 au (text: 830 ± 1 au). The crate's 838 is the v1 value (838.3 ± 6.8 au, from a shorter arc), and its comment calling 830 a misquote is out of date.
- `p9-2025-iras-akari`: the ledger's 47.4586′ is what the paper prints (Table 2, "Angular Separation 47.4586′"). The crate tests' 47.46 is that value rounded.
- `p9-2021-stability`: 41.4 AU is not in the paper. It prints the formula (Eq. 15) and plots the boundary, with numerical maps at a ≈ 500 and 1000 AU, but quotes no critical perihelion at 500 AU. The `published` field was removed.

| Crate | Was | Now | What was done |
|---|---|---|---|
| `p9-2025-simons-forecast` | match | context | Flux limit calibrated to the paper's reach. Since #495 the context number is the reach from Table 3's printed noise (993 AU). |
| `p9-2021-des-catalog` | match | context | The area is our stand-in footprint's. The old eight-row/Rayleigh box test is superseded by all 16 journal objects and an exploratory real-exposure Kuiper replay. It remains context-only: original colours and finite-clone null convergence are unverified. [Inputs and measured comparison](../crates/p9-2021-des-catalog/data/README.md). |
| `p9-2025-new-discoveries` | match | context | JPL orbit solution, not computed here. `published` stays 830 (see above). |
| `p9-2016-holman-payne` | match | context | Reduced model, scanned only near the paper's region. |
| `p9-2019-review` | match | match | Onset bisected to 0.5 AU inside the 25 AU grid interval: 245.1 AU for the 2019 planet (203.3 AU for the 2016 one), against the paper's a ≳ 250 AU, at the default 5%. The paper gives no point value for this planet; 250 AU is its clustering onset (Section 4.2) and the middle contour of Fig. 15 (Section 5.1, which also identifies the onset with the appearance of the anti-aligned equilibrium, the criterion used here). |
| `p9-2025-stellar-flybys` | match | context | Order-of-magnitude estimate under an upper limit. |
| `p9-2019-clustering` | match | match | Kept. The ledger already states the tolerance and its reason. |
| `p9-2020-des-isotropy` | match | match | Kept. Tolerance note added: one significant figure, rounding half-width 17%. |
| `p9-2020-hd106906-motion` | match | match | Kept. The ledger already states the tolerance (the paper's 1σ). |
| `p9-2026-forced-planes` | match | match | Kept. The ledger already states the 0.5° allowance and its reason. |
| `p9-2024-neptune-crossing` | match | context | The paper's own ζ on our null. Section 3.2 and Fig. 4 give ζ = −16.5, about 5σ (σ = 1.8). Our simulated ζ is not a usable alternative: the reduced P9-free run (24 particles, 3 Myr) produces no crossers, so every ξ is zero and ζ = −255 is the 10⁻¹⁵ clamp times 17 objects. A graded comparison needs a paper-scale run. |
| `p9-2026-alpha-slope` | match | context | The fit recovers the law that made its input. |
| `p9-2026-stellar-companions` | match | context | Arithmetic on the paper's printed constant. |
| `p9-2021-act-mm` | match | match | Kept as a radiative-flux check. Section 2 and Table 1: the radius and temperature are Fortney et al.'s, and the fluxes are the ACT authors' own blackbody evaluation of them ("this results in a flux density of 2.3 mJy, 5.3 mJy and 11 mJy"), so a Planck evaluation repeats the paper's method. It is not the search result, and the ledger says so. |
| `p9-2016-wise-coadd` | match | context | The paper's anchor magnitude rescaled to its depth. |
| `p9-2019-tess-yield` | match | context | Stacking arithmetic on the paper's single-image depth. |
| `p9-2025-iras-akari` | match | context | Separation of the paper's two printed positions. The exported 680 AU distance has no published counterpart: the paper's 500 to 700 AU is its search range, and it quotes no distance for the candidate. |
| `p9-2025-akari-refutation` | match | context | Geometry at the paper's printed distance. |
| `p9-2025-russell-albedo` | match | context | Computed from the paper's own radius and albedo. Since shown on the Sect. 5b power-law albedo at 630 au, refitted to the giant planets' albedos (0.3326 against 0.333), still context: a four-point regression on the paper's inputs re-runs its arithmetic. |
| `p9-2016-sheppard-etnos` | match | context | Tabulated angles against the paper's "anti-aligned". |
| `p9-2023-small-spacecraft` | match | context | The formula check remains context; the replacement integrated magnetic value is 1.21924e-13 rad. The printed 1e-9 rad bound is far too loose to validate it; comparing the plotted value needs digitising. Other misses remain. [Scope](numerics/small-spacecraft/README.md). |
| `p9-2026-pulsar-orbit` | match | context | Newtonian reference amplitude, not the inversion. |
| `p9-2026-apsidal-clustering` | match | context | Different samples, 12 objects against 25. Since graded on the Sect. 6 simple method, same 21 objects and statistic as Table 1's Simple column: within. |
| `p9-2025-clustering` | match | context | Baseline catalogue mean; superseded by 9 stable / 1 unstable and 44.75° after Brown-membership correction. Still a reduced reference pipeline, so remains context. |
| `p9-2021-stability` | match | context | Our evaluation of the paper's Eq. 15; the paper prints no value to compare. Since #495 graded on the measured D_a at q = 35 AU: outside. |

Scene text changed where it claimed agreement or left a derived number unlabelled: `p9_2019_review` (refined onsets), `p9_2023_small_spacecraft`, `p9_2024_neptune_crossing`, `p9_2016_wise_coadd` and `p9_2019_tess_yield`. The other scenes already showed both numbers with a "paper:" label and no claim of a match.

The spacecraft follow-up exports the independent integrations but keeps them context-only: the printed magnetic upper bound is too loose to validate the result.
