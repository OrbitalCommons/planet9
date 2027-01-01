# Causes of the ledger’s differing results

Audit baseline: `b443a49` (after #430 and #431), 2026-12-31. At that baseline, the resolved film ledger had **42 match / 39 differ / 33 uncompared**. This report tracks those 39 baseline entries, plus seven subsequently graded differences in the separate table below, using the reproduction code, tests, documentation and the export selected by each ledger key. Later updates and outcomes are recorded below; these are not current whole-ledger totals.

Classification applies to the **specific result row**, not every claim in a paper. OURS-REDUCED identifies a documented model/input substitution; it does not claim that substitution quantitatively explains every residual. UNPUBLISHED identifies a specific unavailable input to the implemented method, not proof that supplying it would close the gap. PAPER-INTERNAL means inconsistent printed inputs/results, not misconduct. Plausible explanations without an established trace remain UNTRACED.

At the baseline, the then-in-flight earth-class, oort-structures, uranus-ranging and secular-octupole crates were excluded from follow-up work; none is among the original 39 rows. Earth-class and uranus-ranging are now included in the seven-row follow-up audit below. No new long simulation was run for either classification audit.

The summary counts the class labels in the 39-row table below, including its
recorded follow-up statuses. Round qualifiers are grouped under RESOLVED or
UNCOMPARED. It is not a tally of the current film verdicts; outcome notes may
supersede classifications retained from the baseline.

| Class | Count |
|---|---:|
| OURS-ERROR | 2 |
| OURS-REDUCED | 7 |
| PAPER-INTERNAL | 6 |
| STATISTICAL | 0 |
| UNPUBLISHED | 5 |
| UNTRACED | 5 |
| RESOLVED | 9 |
| UNCOMPARED | 5 |
| **Total** | **39** |

No row is assigned STATISTICAL: the small integer discrepancies here are deterministic catalogue cuts, and the identified Monte Carlo residuals exceed their stated counting errors. This does not imply all simulation results are seed-stable.

| Class | Crate | Ours → paper (native units) | Evidence |
|---|---|---|
| RESOLVED (#481; was OURS-ERROR, then context-only after #436) | `p9-2013-iorio-new-horizons` | 11.01 → about 10 (was 0.1512974) | The ledger now shows the pinned-Sun amplitude of the Fig. A f_X = 0 geometry, the largest of the six panels, whose curve endpoints the crate reproduces to 0.3 m. It stays context-only: it is about 10% above an approximate published figure, which only a 20% tolerance would pass. The free-falling-Sun countermodel (0.151 m) stays in the export as context. That the paper pinned the Sun is still inferred, not stated. [crates/p9-2013-iorio-new-horizons/tests/headline.rs:24](../crates/p9-2013-iorio-new-horizons/tests/headline.rs#L24) |
| OURS-ERROR | `p9-2022-iras-candidate` | 176.8015 → 225 | The export inverts observed 0.57 Jy using an assumed temperature/mass, then grades it against the astrometrically fitted 225 AU; the latter is not a published thermal-inversion output. [crates/p9-anim-data/src/papers/p9_2022_iras_candidate.rs:138](../crates/p9-anim-data/src/papers/p9_2022_iras_candidate.rs#L138) Resolved in round 15: the ledger now grades `orbit_fit_distance_au`, our refit of the Sect. 6.5 ellipse-plus-drift model to the Table 1 positions (233 AU, 68% interval 192.5-247 AU), which agrees with 225 ± 15 AU; the thermal inversion is context. |
| OURS-ERROR | `p9-2026-stellar-companions` | 40 → 38 | Our anchor is 5 Earth masses at 500 AU (40 at 1000 AU), while the exported paper table identifies the INPOP19a anchor as 10.5 at 650 AU (38.234 at 1000 AU). A different normalization is being graded as replication. [crates/p9-anim-data/src/papers/p9_2026_stellar_companions.rs:17](../crates/p9-anim-data/src/papers/p9_2026_stellar_companions.rs#L17) |
| OURS-REDUCED | `p9-2015-super-earths` | 19.849642 → 3 (was 24.593237) | Film now uses the paper’s mass spacing, δ=2^(1/4), for the first 60 Myr. Correcting same-bin self-stirring leaves early milestones essentially unchanged; the small-body heating and growth history still miss. Seeds 1–3 give 19.45–19.85 Myr to 1 km, with much larger later-size scatter. No paper-scale formation claim. [Resolution and regression audit](numerics/super-earths-resolution.md). |
| UNCOMPARED (Round 11 later-data fit) | `p9-2016-cassini-ranging` | 119 → 117.8 (before 135.5) | Independent variational Earth/Saturn response and 13 nuisance columns fit 623 real INPOP19a normal points. Equal-group weighting gives 120°, while restricting epochs through 2014.4 gives 102°. These later residuals, DE421 geometry and a partial fit cannot reproduce the INPOP15b global adjustment; proximity is not a MATCH. No per-point uncertainties or exclusion confidence claimed. [Data and numerical checks](../crates/p9-2016-cassini-ranging/data/README.md). |
| UNCOMPARED (Round 11 source correction) | `p9-2016-constraints` | joint coverage not computed → ~0.667 (before brightness proxy 0.689) | Source-derived physical-prior brightness replaces the Neptune radius prior and the wrong perihelion direction; survey limits retain native bands. The paper combines sky coverage, linking and Saturn constraints, not one V threshold. The angular brightness diagnostic cannot grade that result. [Method and missing inputs](../crates/p9-2016-constraints/README.md). |
| UNPUBLISHED | `p9-2016-iorio-precession` | 117 → ~130 (was 110.5321) | The fixed-direction tide and both INPOP10a bounds replace the ring proxy. Exact Saturn elements for Fig. 1 are unprinted; DE440 J2000 gives an envelope close to its drawn ~120-degree extension but wider than the approximate abstract summary. The missing input is not claimed to explain the entire residual. [Scope and method](../crates/p9-2016-iorio-precession/src/lib.rs) |
| OURS-REDUCED | `p9-2017-bias` | 0.013248 → 0.012 | Corrected to Brown Sec IV's two-group gap, with fixed parent omega/sign mirrors: 13,248/1,000,000, MC SE 0.0001143. The previous 0.0529675 Rayleigh tail was compared to the wrong statistic. Historical analytic-mask parameters remain unchanged; the 1,248-discovery catalogue is missing. The 10.4% excess remains DIFFERS. [statistic/source audit](../crates/p9-2017-bias/README.md) |
| RESOLVED (Round 12) | `p9-2018-secular-dynamics` | 181.5 → 180 (was 218.5986 → 250) | Round 12: now matches. The model is the paper's: exact ring average, all four giants in the J2 term (Neptune was missing), P9's Eq. 4–5 precession, and the paper's Fig. 17 criterion (the anti-aligned energy maximum overtaking the circular orbit) in place of a linear |B| > |A| test; the three-dimensional secular model is added. The row now grades Fig. 17's circle (180 AU on a 10 AU grid; all eight circles within one step) instead of the abstract's rounded 250 AU. Our 500-particle population librates from about 200 AU, inside §2.2.1's "a ≲ 200 AU circulates, ∼210–300 AU librates". Not a ledger row, still a miss: 77 of 500 go retrograde against the paper's 105. [crates/p9-2018-secular-dynamics/tests/headline.rs:35](../crates/p9-2018-secular-dynamics/tests/headline.rs#L35) |
| RESOLVED (Round 11, geometry) | `p9-2018-wise-search` | 0.767651 → 0.763 (was 0.8263518) | Independent spherical union of the published selected detector tiles replaces the 10-degree Galactic band; overlap is counted once. The approximately 0.465-point area residual and missing small masks remain explicit; photometric completeness is not reproduced. [Source and area conventions](../crates/p9-2018-wise-search/data/README.md) |
| UNCOMPARED (Round 11) | `p9-2020-tess-shiftstack` | 748 → 748 (was 886.6686) | Executes the paper's inclusive Sector 18 integer-shift grid and best-ever maximum on an injected continuous-PSF source; the count is an implementation check, not independent depth/completeness validation. Real-frame subtraction and candidate vetting remain unreproduced. [Method and scope](../crates/p9-2020-tess-shiftstack/src/search.rs) |
| RESOLVED (Round 11) | `p9-2021-act-mm` | 5.270676 → 5.3 (was 4.416757) | Exact Planck flux from Table 1 nominal radius/temperature now matches the ledger at 150 GHz; 229-GHz flux and the full spatial-search envelope remain unreproduced. [Model and scope](../crates/p9-2021-act-mm/src/fortney.rs) |
| UNCOMPARED (Round 11 physical time footprints) | `p9-2021-oort-cloud` | 0.683962 → 0.67 (before 0.319149, unlike end states) | The 4.5 Gyr direct Neptune/P9 run uses the correct late-time observable, with 145/212 anti-aligned snapshots from 14 bodies. One body supplies 36.8% of samples; leave-one-body-out fractions span 50.0%–77.1%. Synthetic initial cloud and omitted stellar passages remain. This small-count proximity is context, not MATCH; zero unresolved retirements. [Run and provenance](../crates/p9-2021-oort-cloud/README.md). |
| UNPUBLISHED | `p9-2021-orbit` | 0.009425 → 0.004 (was 0.013385) | The paper's 11-object sample and its BB19 detection-ensemble bias, rebuilt from the MPC TNO list archived 2021-08-28, replace the vetted 10-object table and crossing-dip null. The documented readings of the bias keep the chance at 0.007–0.013; the authors' per-object bias maps (built from MPC observation records rather than orbit-propagated positions and H-based magnitudes) are not published. The orbit, rerun from the paper's published Table 2 likelihoods, lands within half a sigma (loose). [crates/p9-2021-orbit/tests/headline.rs](../crates/p9-2021-orbit/tests/headline.rs) |
| OURS-REDUCED | `p9-2021-ztf` | 0.5212431 → 0.56173 | Round 11: original 100k orbits + actual ZTF-only HEALPix thresholds give 50.916% brighter than the local threshold, not full recovery. Held-out mapped TP/FP/FN/TN 50636/280/4835/40021; 4228 unclassified, including 702 author recoveries. Nightly asteroid probabilities and injection/linking stream remain unavailable; legacy forecast retained as a miss. Exact paper target is 56173 linked, not 56373 with sufficient sightings. [Data and audit](../crates/p9-2021-ztf/data/README.md) |
| RESOLVED (Round 11) | `p9-2022-des` | 0.05043 → 0.05032 (was 0.0321478) | Original correlated orbit inputs, measured per-exposure depth/cadence and the public simulator's operational cuts replace the calibrated nightly factor. Earlier ZTF outcomes are an explicit prior. Recovery is 87.0874% vs 87.0%; geometry and seed differences remain. [Source and method](../crates/p9-2022-des/data/README.md) |
| RESOLVED (Round 11) | `p9-2022-tess-matched-filter` | 94.15080 → 94 (was 108.6957) | Public Sector 5 WCS/timing and JPL TESS-centred directions, projected independently in Rust, agree with all three nominal two-component tracks within one pixel. Exact mask unprinted; flux recovery/completeness still unreproduced. [Geometry and provenance](../crates/p9-2022-tess-matched-filter/data/README.md) |
| UNTRACED (Round 11 migration audit) | `p9-2022-uranus-tilt` | 91.7239 → 103.49 (caption 103.46; before 87.1824) | Independent five-planet migration and inertial spin replace the prescribed forcing. The 0.125-year-step paper-timescale trial completes 100 Myr; the coarser 0.25-year trial stops at 10.3424 Myr. Short initial-state and IAS15 checks pass, but the long chaotic history is not converged. The original Cartesian Sun state is unarchived and paper/source migration timescales differ; no input or alpha is fitted. The 11.4% peak miss remains DIFFERS; its cause is not isolated. [Run audit](../crates/p9-2022-uranus-tilt/data/README.md). |
| OURS-REDUCED | `p9-2024-occultation-network` | 0.2051665 → 0.125 (before 0.2062237) | Public Murray (2023) conditional albedos replace fixed 0.10: 883 rather than 906 events/clear hour, still below 2000–3000. Two further seeds also miss; albedo is not the dominant cause. Telescope doubling is sensitivity, not causal attribution. Synthetic orbits, missing stellar colours and a reduced nuisance model remain. [Source and controlled audit](../crates/p9-2024-occultation-network/data/albedo-source.md) |
| OURS-REDUCED | `p9-2024-panstarrs` | 0.8174594 → 0.78 (was 0.7196014) | Original 100k physical inputs and published earlier-survey priors replace resampling. PS1 selection remains a calibrated aggregate proxy: 78.2991% standalone vs paper 68.550% / archive 68.745%, with held-out TP/FP/FN/TN 67351/11678/1394/19577. The nightly probability cube and run/version mapping remain unavailable; no flag-counting match. [Audit and source discrepancies](../crates/p9-2024-panstarrs/data/README.md) |
| OURS-REDUCED | `p9-2024-siraj-orbit` | 5.530930 → 4.4 (was 5.950424 with the wrong ten) | One-point-calibrated forcing likelihood, anchored on the paper's Table 1 sample beyond 170 AU (n=20, κ=1.275). Correct Brown-ten membership gives κ=1.603 and 5.53 Earth masses. The paper's sample gives 4.4 by construction, not independent reproduction. [Sample audit](brown-2017-sample-audit.md). A separate verified fit of the 58 published likelihoods gives 4.38463 Earth masses and the printed covariance; this checks the final fitting step only and does not replace the graded estimate. |
| UNCOMPARED (Round 11 method correction) | `p9-2025-ps1-holman` | 0.9312 brightness threshold; paper 0.75769 linking threshold (before 0.8636037) | The old crate invented a stacking gain and an independent PS1 union. The paper uses catalogue injections and a trained linking classifier, and explicitly defers combining overlapping PS1 searches. Original 100k inputs and V-to-w colour integration now supply only a labelled brightness diagnostic (mean efficiency 0.921239); linking inputs remain unavailable. Unsupported cumulative gauge removed. [Source audit](../crates/p9-2025-ps1-holman/data/README.md). |
| OURS-REDUCED | `p9-2025-stacking` | 0.139271875 → 0.18 (was 0.2106248) | Fixed 64-object sample of original prior survivors, 47,112 real public ZTF image intersections and independent weighted photometry replace the uniform-depth/emulated-population union. 41 pass SNR 10; sampling-only 95% interval 0.112659–0.162423 lies below the paper. Science-image limits replace difference-image pixel-noise estimates; no recovery experiment or MATCH. [Data and control](../crates/p9-2025-stacking/data/README.md). |
| RESOLVED (Round 11) | `p9-2026-iorio-precession` | 562.033873 → ~560 (was 347.7958) | All four fixed-direction rates and the paper’s explicit declination band replace the ring/single-bound proxy. The second sky band still gives 546.6/654.2 AU versus the prose’s rough 600/700; no full ephemeris refit. [Method and misses](../crates/p9-2026-iorio-precession/src/directional.rs) |
| RESOLVED (source follow-up; Galactic Centre reading stays PAPER-INTERNAL) | `p9-2009-iorio-saturn` | 2.097596e-26 → 2.1e-26 (was -1.435385e-26) | The published K belongs to the direction printed in arXiv v1-v5 and the journal (183.15, -5.61 degrees), where we reproduce it. v6 corrected the direction to 266.744, -5.407 without recomputing; there K is -1.435e-26, so the retrograde residual cannot come from a positive mass toward the Galactic Centre. [Version history and both evaluations](../crates/p9-2009-iorio-saturn/src/lib.rs) |
| PAPER-INTERNAL | `p9-2017-bimodal-nodes` | 40 → 41 | The printed rejection rule removes 2013 FS28 because 98.78/196.70 = 0.502 > 0.5; it is absent from the paper’s removed-object list, leaving 40 rather than 41. [crates/p9-2017-bimodal-nodes/tests/headline.rs:158](../crates/p9-2017-bimodal-nodes/tests/headline.rs#L158) Source follow-up: the archived JPL comet file does not bear on this count. It does reproduce the paper's comet numbers outside the ledger row (Fig. 1 sample sizes, IQR and bars; "> 8σ" 8.2σ; "about 3.7σ" 3.75σ), and adds a second miss: the 150-vs-250 AU dip is 3.61σ, not "over 4σ", and the paper's 118-object histogram needs a cut it does not state. [Comet sample](../crates/p9-2017-bimodal-nodes/src/comets.rs) |
| PAPER-INTERNAL | `p9-2020-engineering-orbit` | 18.78351 → 18.93 | The stated H/G/distances/phase put the H–G magnitude at 18.78351 rather than 18.93; separately, the stated 10-degree phase is impossible at 84.4 AU (maximum 0.679 degrees). [crates/p9-2020-engineering-orbit/tests/headline.rs:14](../crates/p9-2020-engineering-orbit/tests/headline.rs#L14) |
| PAPER-INTERNAL | `p9-2020-ism-forces` | 39596.09 → 4800 | Eq. 15’s SNR threshold must enter cubically: the printed coefficient effectively uses 3 instead of 3³; Eq. 14 independently supports a mass near 4×10⁴ g. [crates/p9-2020-ism-forces/src/lib.rs:32](../crates/p9-2020-ism-forces/src/lib.rs#L32) |
| PAPER-INTERNAL | `p9-2021-close-encounters` | 7 → 9 | Direct a(1+e) on printed Table B.1 gives 7/18/22 below 300/400/500 AU, versus text 9/18/23; this deterministic census mismatch is not Poisson noise. [crates/p9-2021-close-encounters/tests/headline.rs:77](../crates/p9-2021-close-encounters/tests/headline.rs#L77) |
| PAPER-INTERNAL | `p9-2026-cold-classical` | 0.001733986 → 0.003 | Integrating printed Eq. 4 with quoted size-law/albedo/density gives 0.001734 Earth masses; widening 5–300 km to 0.1–3000 km gives only 0.00183, so the quoted 0.003 is not recovered by adding the tails. [crates/p9-2026-cold-classical/src/lib.rs:104](../crates/p9-2026-cold-classical/src/lib.rs#L104) Source follow-up: the observed sample is now rebuilt from the public free-element catalogue (ApJL 994 L36 Table 1 joined to the Volk & Van Laerhoven classification a, both CC-BY-4.0): 742 objects against the paper's 741, per-bin Rayleigh modes of Eqs. 20-21 within 0.5σ of the printed values (largest: 44.5 AU σe 0.05145 against 0.052), bootstrap errors of Eqs. 22-23 within 5%, and the χ²ν of Eq. 24 now scores against these computed profiles. This catalogue cannot touch this row: it has no magnitudes or sizes and is not a debiased population, so the 0.58 mass shortfall, an integral of the Kavelaars et al. size law with the paper's albedo and density, stays as it was. [Observed sample](../crates/p9-2026-cold-classical/src/observed.rs) |
| UNPUBLISHED (source follow-up: miss widened) | `p9-2017-binary-stripping` | 0.002787 ± 0.000016 → < 0.0019 (was 0.002494 ± 0.000019) | The paper's generator is "similar to" arXiv:1406.0715, which applies the 90 au and declination cuts at perigee, the closest approach of the test orbit and Earth's orbit. The crate had applied them to the heliocentric position at a random mean anomaly. With the selection as specified the joint probability is 0.00279 (1.47 times the bound, more than 50 times the Monte Carlo scatter) and the perihelion fraction becomes 0.0417 against the published 0.030, where the unspecified random-epoch selection had given 0.0297; the pole fraction stays at 0.031 against 0.023. 32% of drawn orbits survive against the paper's "about 20%". The authors' generator differs from the printed description in a way neither paper states. The pole separation is now compared like with like: barycentric 4.0589 degrees against the published 4.059. [Selection and results](../crates/p9-2017-binary-stripping/src/chance.rs), [summary](../crates/p9-2017-binary-stripping/src/lib.rs) |
| UNPUBLISHED | `p9-2017-planet-x-audit` | 19.48607 → 31.7 | After correcting the start epoch and extending through closest approach, the result still depends on the unpublished AstroGrav GUI orientation and exact pre-collision stopping event; neither is fitted to Table 3. [crates/p9-2017-planet-x-audit/src/lib.rs:11](../crates/p9-2017-planet-x-audit/src/lib.rs#L11) |
| RESOLVED (source follow-up) | `p9-2017-vn112-pair` | 4.055657 → 4.056 (was 4.064649) | The paper prints its two orbits at epochs 200 days apart. Table 1 of the authors' follow-up (arXiv:1709.06813) gives both at JD 2457800.5; its heliocentric columns give 4.0557 degrees (and 14.19 for the perihelia, published 14.2), its barycentric columns 4.0589, the follow-up's own figure. [Elements and three-way comparison](../crates/p9-2017-vn112-pair/src/lib.rs) |
| UNTRACED (Round 11 covariance audit) | `p9-2018-similar-orbits` | 0.0108904 → 0.009096 (unchanged) | Real later DES Y4 covariance exists for QV89 only. Its substitution gives 0.0108908; a finite-clone variant gives 0.010888 and the cited source-selection variant 0.0070244. Cross-element correlations with fixed marginals cannot change the additive mean metric; missing covariance alone does not explain the 20% miss. Original fits/epoch treatment and exact population remain unavailable. DIFFERS retained. [Audit and provenance](../crates/p9-2018-similar-orbits/data/README.md). |
| UNPUBLISHED | `p9-2022-gomes-tracking` | 3.704992 → 1.07 | Polar ring–planet degeneracy explains the maximum: ring priors alone are worth 3.3 Earth masses. The real Cassini epochs (JPL file plus the 623 INPOP19a normal points) now replace the filled 2014–2017 years and move the maximum only from 3.690 to 3.705 (3.70–3.72 in every Cassini reading), so sampling does not break the degeneracy; the paper's per-point weights and H-derived asteroid masses remain unpublished. [crates/p9-2022-gomes-tracking/src/lib.rs:82](../crates/p9-2022-gomes-tracking/src/lib.rs#L82) |
| PAPER-INTERNAL (was UNTRACED; traced to the version history, cause unknown) | `p9-2009-iorio-tidal` | 139.6195 → 147 | arXiv v2's Hooke-only table (Earth 130 AU) follows from Table 1 at 0.5 mas/cy, to 1.3 AU on all eight values. From v3 on every row is that table times 1.136 (K tighter by 1.468), equivalent to 0.34 mas/cy. Neither change v3 states, the z-axis term (0.06%) or "the maximum value" of the allowance (0.94 or 1.08 of v2), gives the factor. [Version history](numerics/iorio-tidal-polar-normalization.md) |
| UNTRACED | `p9-2014-iorio-vp113` | 243.5954 → 350 | The computed weakest ecliptic direction is 244 AU; across/along apsidal directions give 346–425 AU and the median is 372 AU. Both arXiv versions retain the same approximate interval without defining its directional summary. Latitude, uncertainty convention and Earth-inclusion checks do not establish its origin; further integration cannot resolve an unspecified statistic. [Trace and version check](numerics/vp113-directional-summary.md) |
| UNTRACED | `p9-2018-cmb-optical` | 2614.985 → about 3500 | The source-vector Figure 3 normalization is 10 mJy at 700 AU, versus 5.582 mJy from the stated 50 K Neptune-radius Planck model. Figure 4 crossings agree with Figure 3; the old 3300 AU reading is superseded. Cowan’s measured-Neptune scaling would give 9.566 mJy, but Baxter does not state that choice. One arXiv version, no plotting code: cause still unconfirmed. [Normalization and follow-up](numerics/cmb-optical-normalization.md). |
| UNTRACED | `p9-2025-akari-refutation` | 22.91831 → 25 | 2/d at the assumed 300 AU near edge gives 22.918 arcmin; the ledger compares the approximate quoted 25 arcmin endpoint. Whether the difference is rounding or a different near-distance bound is not traced. [crates/p9-2025-akari-refutation/src/expected_motion.rs:36](../crates/p9-2025-akari-refutation/src/expected_motion.rs#L36) |

## Follow-up order

Open a separate PR per OURS-ERROR correction and per UNTRACED investigation, starting with the short calibration/comparison fixes. Preserve physical countermodels and explicit misses; do not normalize models to make the ledger green.

1. Stellar-companion envelope: verify and use the paper’s anchor; retain an explicitly labelled alternative if useful.
2. IRAS candidate: distinguish thermal inversion from the astrometric distance and remove the invalid point comparison.
3. New Horizons: separate the curve reproduction from the free-fall countermodel; do not turn the inferred author implementation into a proven fact.
4. AKARI endpoint: trace the stated distance range and numerical precision.
5. Iorio tidal polar bound: trace the 0.34 versus 0.4 mas/cy allowance.
6. VP113: trace the directional summary and uncertainty convention.
7. CMB/optical: trace Fig. 4 radii/flux/depth normalization.

## Round 10 follow-up outcomes

The 39-row table above tracks the initial audit cohort with later row updates,
not the remaining ledger tally. The counts in this section are historical.
Each follow-up preserves an explicit miss where the source cannot settle it:

| Entry | Outcome | Evidence |
|---|---|---|
| Stellar companions | Correct Eq. 29 normalization; now matches the rounded mass limit | [trace](numerics/stellar-envelope-normalization.md) |
| IRAS candidate | Thermal distance versus motion-fit distance is context-only | [trace](numerics/iras-distance-comparison.md) |
| New Horizons | Free-fall countermodel versus pinned-Sun reconstruction is context-only | [trace](numerics/new-horizons-comparison.md) |
| AKARI endpoint | Our comparator was wrong: §4 prints 22.9 arcmin, which matches | [trace](numerics/akari-parallax-endpoint.md) |
| Iorio tidal | PAPER-INTERNAL normalization mismatch with the printed equations/allowance; later traced to arXiv v3 rescaling v2's reproducible Hooke-only table by 1.136, which nothing v3 states accounts for; cause unknown; miss retained | [trace](numerics/iorio-tidal-polar-normalization.md) |
| VP113 | UNTRACED retained; source inputs verified, updated directional summary unspecified | [trace](numerics/vp113-directional-summary.md) |
| CMB/optical | UNTRACED retained; plotted brightness normalization localized, its origin unconfirmed | [trace](numerics/cmb-optical-normalization.md) |

After these changes, the regenerated ledger has **44 match / 35 differ /
35 uncompared**. The remaining 35 differing entries comprise 21 OURS-REDUCED,
7 PAPER-INTERNAL, 5 UNPUBLISHED, and 2 UNTRACED. This is not a claim that
remaining matches independently validate each paper's complete model; the
matching entries are audited in [ledger-matches.md](ledger-matches.md).

## Round 11: ACT thermal inputs

The ACT result row changes from differs to match, with the existing default
5% relative tolerance unchanged: 5.270676 vs 5.3 mJy. Current tally becomes
**45 match / 34 differ / 35 uncompared**; 20 of the original 21 OURS-REDUCED
result rows remain. The baseline counts above are historical. This resolves
only the 150-GHz result row, not the full ACT moving-source search.

## Round 11: Iorio's fixed-direction tide

The 2016 precession entry remains a ledger miss against the abstract's approximate
130-degree lower edge: 117 degrees replaces 110.5321. Both INPOP10a signed
rate intervals are now applied in the equatorial frame, using the shared core
Gauss quadrature. Figure 1's full allowed region is exported, including holes;
its visibly wider range is distinguished from the prose summary. Exact Saturn
elements for that figure are unavailable, so the row is now UNPUBLISHED rather
than the removed ring-model substitution. No tolerance or target was adjusted.

The combined Round 11 ledger stays at **45 match / 34 differ / 35 uncompared**;
the remaining differs comprise 19 OURS-REDUCED, 7 PAPER-INTERNAL,
6 UNPUBLISHED and 2 UNTRACED.

## Round 11: four Saturn-rate bounds

The 2026 Iorio result changes from differs to match: 562.033873 AU versus
approximately 560 AU, replacing 347.7958 AU with the existing tolerance.
The Brown–Batygin sky-band minimum for 8.4 Earth masses also agrees
(672.651672 versus ~670 AU). The Holman–Payne band remains below the
prose summary: 546.648128/654.237752 versus ~600/700 AU. Both misses are
retained in the tests and film. Four EPM2017 rate bounds, inflated tenfold as
in the paper, replace the single-bound coplanar proxy; the exact Saturn
input state and a dedicated ephemeris fit remain outside this reproduction.

After all three Round 11 changes, the ledger is **46 match / 33 differ /
35 uncompared**. Remaining differs: 18 OURS-REDUCED, 7 PAPER-INTERNAL,
6 UNPUBLISHED and 2 UNTRACED. Earlier tallies above are historical.

## Round 11: TESS integer-pixel search

The Sector 18 comparison now executes the paper's integer-shift algorithm,
not the generic continuous orbit metric: each trial sums aligned,
baseline-subtracted images with zero-padding, and each output pixel retains
the largest positive sum across trials. All 748 paths are executed on a
noiseless continuous-position Gaussian source; the source's displacement and
starting pixel are recovered. Tests also check non-wrapping edges, positive
maxima rather than sums across trials, and full exposure coverage at the peak.
The inclusive endpoints follow §4.4; §3.2.1 prints inconsistent strict
inequalities, and Sector 19 endpoints are inconsistent between §4.3/§4.4.

The grid count is not an independent paper result: 748 is 44 × 17 from the
printed endpoint limits. This entry is therefore context-only (uncompared),
with the executed grid and injection recovery retained as algorithm checks. Real TESS frames, polynomial/PCA subtraction, source
vetting and completeness remain unreproduced. The legacy depth's 17.15-mag
single-frame anchor is calibrated from the published V=21 sensitivity, not a
prediction. The scene now states that limitation and removes the circular
claim that the survey is independently predicted to be deep enough.
A real comparison needs Sector 18/19 FFI cutouts with the temporal/spatial
masks, polynomial and PCA baseline subtraction, then injection/recovery
completeness or a comparison against the published candidate list on those
frames. The combined ledger is **46 match / 32 differ / 36 uncompared**.
No match is credited for arithmetic on printed grid endpoints.

## Round 11: observed TESS track geometry

The 2022 TG422 comparison now uses public Sector 5 observation metadata and
JPL directions as seen from TESS, projected through the detector WCS in Rust.
The computed horizontal shifts are Sedna 46.5694, BP519 75.5524 and TG422
94.1508 pixels, versus the paper's nominal 46, 75 and 94. Both components
agree within one pixel; the old TG422 scalar rule remains 108.6957 pixels.
Unlike the 2020 grid count, the nominal displacement is a result both the
paper and this reproduction compute, not arithmetic on printed grid inputs.

Only a 4 KB derived metadata fixture and source query are archived. The
paper's exact time mask is unpublished: first/last QUALITY=0 frames are used
without fitting the time span, and the local TAN WCS omits full-field
distortion and pointing jitter. This validates nominal geometry, not actual
image subtraction, detected flux significances or completeness. The ledger's
unchanged two-pixel absolute tolerance now passes. After the 2020 entry's
context-only correction, the ledger is **47 match / 31 differ / 36 uncompared**.

## Round 11: real WISE tile geometry

The published tile centres and selection flags are now data inputs to a
shared core spherical-polygon union. WISE detector corners use the stated
2048-pixel size and 2.75-arcsec plate scale. One million equal-area directions
give 0.767651 coverage (31,667.9 square degrees), versus the paper's rounded
0.763 / 31,480 square degrees and the former uniform-band 0.8263518.
Independent NumPy projection agrees; 100,000 to 400,000 to one million
directions give 0.767690, 0.7676475 and 0.767651. Overlaps count only once.

The tile-level flags are the authors' inputs, not a regenerated 2MASS
confusion analysis. This is a geometric area calculation, not the trivial
13,919/18,240 tile-count ratio (0.763103). The latter is consistent with the
paper's quoted area, but is not the union of overlapping detector polygons.
The approximately 188-square-degree residual remains: the unprovided
external-galaxy ellipses total only 6.6 square degrees and cannot explain it
alone. Exact sub-tile ownership is also unavailable. The public completeness
map's nonzero area is independently 0.767217, closer to the actual union.

This comparison passes the unchanged tolerance for coverage, but does not
validate limiting depth, orbit linkage, parallax smearing or completeness.
The scene labels those infrared calculations as limited scenarios. No
survey boundary is adjusted to fit the headline area.

## Round 11: DES exposures and conditional exclusion

The independently simulated result changes from approximately 3.2% additional
exclusion to 5.043%, against the paper's 5.032% (5032 of 100,000). Its original
correlated population is now an input, rather than a posterior emulator;
only the earlier ZTF outcome is retained as a conditional prior. The DES
recovery flag is excluded from the model and retained separately for validation. Measured exposure efficiencies and dates replace
the fitted 0.255 night-usability factor. The cumulative 61.216% therefore
combines the **published ZTF prior** with independently simulated DES, not
with the workspace's still-reduced ZTF forecast.

11,694 objects cross observed fields (paper 11,709), of which 10,184 recover
(paper 10,187), or 87.0874% versus 87.0%. CCD-only crossings number 11,487;
using that narrower denominator would incorrectly report 88.6% recovery.
The public simulator also uses a paired-minimum triplet rule, stricter than
literal existence of a qualifying triple: the latter would recover 10,433
for identical draws. The implementation preserves and tests this distinction.
Seeds 2022–2026 yield 10,183–10,211 recoveries and 5,028–5,053 unique DES
exclusions. The original seed is not printed. The pre-paper October 2021 library uses
0.1-day groups; the August 2022 change to 0.4 days reduces recovery by five
objects for the same seed. Exposure columns used here are unchanged since
October 2021; mean CCD geometry, Keplerian propagation and rounded original
inputs are explicit remaining approximations. No calibration targets enter
the model. Alternative-surface recovery is not newly claimed as reproduced.

Held-out DES validation (seed 2022): TP 9,872, FP 312, FN 315, TN 89,501.
The additional-beyond-ZTF matrix is 4,851 / 192 / 182 / 94,775. All published
DES detections intersect the model's fields and CCDs. The v2 archive has
5,033 DES-only flags, versus the paper's 5,032; that one-object disagreement
is explicit. Model seeds 2022 and 2023 disagree on 448 objects, compared
with 627 model/author disagreements. This quantifies stochastic variation
but does not establish that all remaining discrepancies are random. The
validation labels are read only by a separate executable, after simulation;
counting them is not credited as a reproduction.

## Source follow-up: Bougakov et al. nominal series

`p9-2026-variable-galactic-tides` was context-only (4.06 against the
abstract's "order of magnitude"); it had no row in the table above. The
authors' tabulated nominal series (Zenodo 10.5281/zenodo.20933813, CC-BY-4.0)
is now archived in reduced form and compared row by row.

| | Paper text | Authors' nominal file | Before | After |
|---|---:|---:|---:|---:|
| G3 max/min, nominal orbit | "an order of magnitude" (ensemble) | 3.208 | 4.063 | 3.225 |
| max \|G1/G3\| | about 0.5 | 0.489 | 0.461 | 0.486 |
| max \|G2/G3\| | about 0.25 (0.26 in Sect. 5.3) | 0.262 | 0.331 | 0.263 |
| max \|G4/G3\|, \|G5/G3\|, \|G6/G3\| | up to 0.1 | 0.035, 0.071, 0.008 | 0.028, 0.089, 0.011 | 0.035, 0.071, 0.008 |
| Solar density, M☉/pc³ | 0.108 | 0.1084 | 0.1085 | 0.1083 |

The earlier difference was OURS-ERROR in two inputs the paper states: the
spiral arms are evaluated in closed form (we had solved them from a density
cut at 130 pc, following the linked example), and the radial taper is 0.5 kpc
wide (we had kept the example's 0.3 and 1.16 kpc). Evaluating our field at
the authors' tabulated positions puts the whole difference in the arms: G1
residual 22% before, 0.44% after. A sign in the tide frame (G5, G6) was also
wrong and is fixed; no headline depended on it. The alternative-orbit series,
which informed nothing, is reproduced to 0.05% in G3 max/min.

The ledger row is now a point comparison against the file's 3.208 at the
default 5% and matches (COMPUTED: our own orbit integration in our own build
of the potential; the paper had to compute the same series for Fig. 8 and its
table, though it does not print the ratio). The abstract's "order of
magnitude" is the pooled range of the million-orbit ensemble and is not
graded; our 1000-draw ensemble gives a factor 4.9 in G3 and a density range of
0.027–0.183 M☉/pc³ against the paper's "roughly 0.03 to 0.20". Still
untraced: a 6.7 pc rms radial and 0.5 Myr phase difference over the gigayear.
This entry moves from uncompared to match.

## Source follow-up: common-epoch elements for the VN112 pair

The 2017 pair row changes from differs to match: 4.0557 against the
published 4.056 ± 0.003 degrees (was 4.0646), with the tolerance unchanged
at the published formal error. The paper prints the new 2013 RF98 orbit at
epoch JD 2457800.5 but 474640 only at 2457600.5. Table 1 of the authors'
follow-up (arXiv:1709.06813) gives both at 2457800.5; its 2013 RF98
heliocentric column is the paper's own, digit for digit. With the
heliocentric columns the three separations are 14.187, 4.0557 and 14.062
degrees and round to the printed 14.2, 4.056 and 14.1. The barycentric
columns give 4.0589, which is the follow-up's own "4.059 ± 0.003", so the
two papers differ by the choice of origin. The mixed-epoch value stays in
the tests and the export, and on screen as the point that misses.

The comparison is geometry on printed elements (ARITHMETIC in the terms of
[ledger-matches.md](ledger-matches.md)), as it was before. Still not
reproduced: the 2016 August perihelion and velocity separations (10.25 and
10.15 against 9.8 and 9.5 degrees, limited by an argument of perihelion
printed to the whole degree), the chance-pair probability, the spectra and
the backward integrations.

## Source follow-up: the direction behind Iorio's Saturn result

The 2009 Saturn row changes from differs to match by changing what is
compared, not the model. arXiv v1-v5 and the journal (The Open Astronomy
Journal 3, 1) print the Galactic Centre as lambda 183.15, beta -5.61 degrees
and derive K = 2.1e-26 s^-2 from it; v6 ("Typos in eq. (17) and eq. (18)
corrected") prints 266.744, -5.407 and leaves K, -q and all ten distances
unchanged. Our orbit-averaged Gauss equations with JPL mean elements give
2.098e-26 at the first direction (the solar-mass distance is 12,363 AU
against the printed 12,366) and -1.435e-26 at the corrected one. The ledger
now grades K at the direction the paper computed it for, 2.098e-26 against
2.1e-26 with a 2.5% tolerance (the paper prints two figures); the earlier
row compared our K at one direction with the paper's K at another.

What does not reproduce is unchanged and stays on screen and in the export:
at the Galactic Centre the retrograde residual needs negative K, so the
paper's physical reading (a body toward the Galactic Centre, or the MOND
quadrupole) is not supported. That is a PAPER-INTERNAL fault with a known
cause, the uncorrected K of v6. `n_X = -x` gives 2.09e-26 and cannot be
excluded as the direction actually used; the four-figure distances prefer
183.15, -5.61 (0.02% against 0.07%), weakly, because Saturn's elements are
not printed. How 183.15 arose is not known.

## Source follow-up: Siraj, Chyba & Tremaine's Tables 1 and 2

The 2024 orbit row stays a miss, smaller: 5.95 against the published 4.4
Earth masses (was 6.96). Tables 1 and 2 were read from the arXiv LaTeX
source (v2; Table 1 is identical in v1) and archived in the crate as two
small CSV files with checksums. The crate's input sample was never this
paper's: it is the workspace's 10-object Brown (2017) set, of which eight
are in Table 1. What the crate attributed to this paper was the calibration
anchor, κ = 1.09 from "2.7σ at n = 21"; those are the 2026 follow-up's
numbers (arXiv:2604.25990), not this paper's. Table 1 has 20 stable or metastable objects beyond the paper's
a_sep = 170 AU; their mean resultant length is 0.537 (Rayleigh p = 0.0031),
κ = 1.275. With that anchor the 10-object sample (κ = 1.725) gives 5.95
Earth masses at 290 AU. Fed Table 1 itself, the posterior returns 4.4 by
construction, so that is not counted as a match.

Two published uncertainties in `p9-core` were also wrong: mass 1.0 (paper
1.1) and inclination 1.7° (paper 5.0°). With 5.0° the crate's quadrature
tension against Brown & Batygin (2021) falls from 2.11σ to 1.75σ; the old
"> 2σ, incompatible" test passed only because of the 1.7°. Under the paper's
covariance matrix (Sect. 4, now in the crate) the 2021 point lies at
Mahalanobis distance 4.46. That is a point, not the paper's 0.06% of the
2021 reference population. Table 2 shows the crate's ridge variable m/a_p³
scattering by 0.22 in ln across the 58 plausible top-2σ runs, against 0.12
for q_p/m_p, the combination the paper finds well confined. The 300
simulations are not released, so the likelihood itself is still not
reproduced.

### Brown-ten membership correction

The prior Siraj 5.95 reference value above is superseded by 5.53093 after
replacing CR105/RX245 with FE72/SY99. The paper's 4.4 calibration anchor is
unchanged; this remains DIFFERS. See [the per-consumer audit](brown-2017-sample-audit.md).

### New differing entry after the baseline: commensurabilities

Cause: **OURS-REDUCED**. The source-corrected six Table 1 orbits in
`p9-2016-commensurabilities` give **2 unstable against the paper's 3**, replacing
the previous 3/3 MATCH. The film still runs one nominal clone per object for
30 Myr with M=0 and a 5% semimajor-axis excursion criterion; this is not the
paper's full phase-matched experiment. VN112's maximum excursion changes from
0.141918 to 0.049120, crossing that fixed criterion; the gate was not retuned.
This newly differing entry is outside the historical 39-row baseline table
and its class-count summary. See the [sample audit](brown-2017-sample-audit.md)
for every consumer and the new 37/26/56 film tally.

## Ledger compare batch 2 (#481): four uncompared entries converted

Four entries from `reports/ledger-uncompared.md` now show a like-for-like number. Two are graded and differ; they join the ledger outside the 39-row baseline table. The other two stay context-only: New Horizons (the row above) and `p9-2026-flyby-evolution`, whose Table 1 belt share depends on an undefined hot-belt box (0.440 with the crate's grouping, 0.242 with the printed boxes, against 0.416).

- `p9-2022-low-inclination`: 302.387 Myr → ~100 Myr (Sect. 3), superseding 262.292 after correcting the paper’s heliocentric input frame. The nominal 320 Myr four-giant run at 180-day steps is archived; the period miss widens to a factor of 3.0. The exact osculating epoch, covariance and authors’ period estimator remain unavailable, so the discrepancy stays UNTRACED. [Controlled rerun and source-epoch clue](numerics/low-inclination-frame.md).
- `p9-2024-oort-selfgrav`: 29.2% → 25% (Sect. 3), the giant planets' share of the Hamiltonian at a = 1000 AU, q = 30 AU, evaluated on the paper's Eq. (4) action. The other four printed shares agree at the paper's whole-percent rounding (1.2% against "less than 2%", 7.4% against 7%, and at a = 5000 AU 10.7% against "approximately 10%" and 2.2% against 2%). The earlier 6.2 / 10.8 / 20.5% were at a fixed i = 30°, not the paper's orbits. Class: UNTRACED.

## Oort-cloud footprint correction

The old 31.9149% end-state fraction was unlike the paper's 67% late-time
footprint fraction. The new direct Neptune/P9 experiment applies the same
observable cuts over 4.5 Gyr, with JSU J2/J4 and the Galactic vertical tide.
Its synthetic 96-body cloud yields 145 anti-aligned footprints out of 212
(68.3962%), but these come from just 14 bodies. One body supplies 36.8% of
the samples; leave-one-body-out fractions range from 50.0% to 77.1%.
This is context-only, not a MATCH. The IOC initial ensemble is synthetic,
field stellar passages are omitted, and a small-count numerical proximity
cannot establish the paper's result. There were zero unresolved retirements.
See the [run provenance and limits](../crates/p9-2021-oort-cloud/README.md).

The accompanying disk run yields 2963/4264 = 69.4887% from 42 contributing
bodies, versus the paper's 88%. Its leave-one-body-out range is 65.4%–73.0%
(not a confidence interval). Thus the paper's 21-point population contrast is
also not reproduced; the simulated contrast is only 1.1 points. Both cohorts
completed 4.5 Gyr in under 46 minutes on six threads, with zero unresolved
retirements. The disk shortfall remains visible beside the ungraded cloud.


## Seven subsequently graded differences: source audit after #490

Audit tree: `07c5330`. The seven entries below supplement, rather than replace,
the historical 39-row table. Three already had provisional classifications in
notes above; this table collects all seven and checks the selected result
against its paper and implementation. Numbers are the checked-in film exports,
not a new simulation. No verdict, tolerance, source code or film data changes
in this audit. The current film remains **38 match / 29 differ / 52 uncompared**.

| Class | Crate | Ours → paper (native units) | Evidence and next discriminating check |
|---|---|---|---|
| OURS-REDUCED | `p9-2016-commensurabilities` | 2 → 3 unstable objects | [Paper §§2–3, Table 1](https://arxiv.org/html/1604.06241) uses epoch JD 2457400.5 Cartesian states, nominal and uncertainty-control orbits, and integrations extending ±200 Myr. [Our export](../crates/p9-anim-data/src/papers/p9_2016_commensurabilities.rs) instead follows one nominal orbit per object for 30 Myr, sets their mean anomalies to zero, averages the inner giants, and defines instability as a 5% semimajor-axis excursion. The correct six objects do not make these experiments equivalent. Recover epoch-matched phases and the paper's event definition before attributing the one-object shortfall to chaos. |
| OURS-ERROR (inclination convention corrected; benchmark still DIFFERS) | `p9-2016-obliquity` | 12.1191° → characteristic lower end ~15° (was 9.1748°); upper end 38.0469° → ~30° | The old input was inclination to total orbital angular momentum including P9, but was presented as mutual inclination to the giant planets. Correcting that convention gives 12.55° at (20 Earth masses, 400 AU, e=.4), versus 12.85° from independent integration of the paper’s printed Hamiltonian; the old output was 9.58°. All 14 bracketed audit cells differ from the printed equations by ≤0.57° after correction. The paper’s equations themselves give 12.36° at (20,400,.3), so its characteristic 15° is not a strict minimum. Approximate Fig. 2 arrow-anchor checks and solar-spin normalization caveats are explicit; no new MATCH is claimed. [Equation audit and reproducible inputs](numerics/obliquity/README.md). |
| UNTRACED (input-frame error fixed; residual widened) | `p9-2022-low-inclination` | 302.387 Myr → ~100 Myr (before 262.292) | Section II explicitly gives heliocentric elements; our initializer had treated them as barycentric. Correcting that input frame and rerunning the nominal 320 Myr four-giant orbit gives 302.39 Myr, i=4.10–7.35°, and maximum perihelion change 0.066 AU. The planet set and 180-day step agree. A source-only comment dates an old distance to JD 2456543.7 but does not establish the osculating epoch or simulation start; J2000 remains an assumption. Full covariance and the authors’ inclination-period estimator remain unavailable. The frame correction does not explain the residual, so it stays UNTRACED and DIFFERS. [Source and archived controlled rerun](numerics/low-inclination-frame.md). |
| UNTRACED (orbit/denominator audit) | `p9-2024-oort-selfgrav` | 29.1958% → 25% (unchanged) | Section 3’s shares use the 3-Earth-mass Figure 3 cloud and Eq. (4) action, already used by the export; not Figure 4’s 1-Earth-mass orbit. At q=30 the action is planar, so argument of perihelion cannot change the share. Using q=30.07 gives 29.1241%; 128→4096 quadrature changes the disputed share by 1.2e-14, and an independent eccentric-anomaly average agrees. The literal printed-sign denominator gives 70.17%, not 25%. No tested convention explains the residual; no tuning or verdict change. [Reproducible orbit/share audit](numerics/oort-selfgrav/README.md). |
| OURS-REDUCED | `p9-2026-earth-class` | 4/16 = 25%, 95% interval 7.3%–52.4% → 59.3% | [Paper §§2.1–2.3, Table 2 PX2 #7](https://arxiv.org/abs/2611.39197) starts from a grainy-migration population and pools selected runs. [Our documented model](../crates/p9-2026-earth-class/src/lib.rs) substitutes a primordial scattered disk, averaged JSU and 56 particles; it reaches the same 4.5 Gyr duration with zero unresolved retirements. Across the four PX2 models, 15/18 survivors initially beyond 150 AU become extreme versus 1/50 inside, demonstrating sensitivity to the substituted population mix. The paper's 59.3% falls outside the archived run's 95% interval, so STATISTICAL alone is not supported. An independently supplied migration-built disk is the next useful input; the original multi-month migration runs are outside this audit's compute budget. |
| UNPUBLISHED | `p9-2023-uranus-ranging` | 0.479821° → 0.15° | [Paper §§2.1–2.3, Eq. (5)](https://arxiv.org/abs/2303.16830) specifies the nine-parameter likelihood but not the spacecraft's initial Cartesian state or an exact posterior-width estimator. [Our model and checks](../crates/p9-2023-uranus-ranging/src/lib.rs) implement that simplified spacecraft-only force model, reconstruct the cruise and run MCMC; agreement with its Fisher check and <2% change from replacing Kepler geometry with HORIZONS rule out those two substitutions as explanations for a threefold width gap. The missing cruise state/width convention blocks exact replication; it is not established that either explains the full miss. Obtain those inputs before rescaling the noise. The physical tidal countermodel is explicitly not the graded quantity. |
| UNPUBLISHED | `p9-2026-orbit-disruption` | 0.319415 → 253/476 = 0.531513 encounters/run | [Paper Appendix G, Table 2](https://arxiv.org/abs/2612.02363) defines the shift metric but not the instants or averaging used to measure it across an encounter. [Our model](../crates/p9-2026-orbit-disruption/src/lib.rs) documents missing H87 dispersions, within-type stellar masses and some phases, plus secular evolution between close passages. Changing the osculating-element convention/measurement window moves the counts by as much as the miss, so a specific missing operational definition blocks like-for-like comparison. The graded export is 120 runs/set at b < 2500 AU; the crate's 1200-run results are separate checks, not this number. Full 480-run direct integration is estimated at 77 CPU-days and is not proposed. These are encounter counts per run, not a binomial fraction of runs with any encounter; a Poisson-style count check alone cannot settle the definition mismatch. |

Class counts for **these seven additions only**: OURS-ERROR **1**, OURS-REDUCED **2**,
UNPUBLISHED **2**, UNTRACED **2**. Combining these with the historical table's
recorded statuses gives 46 tracked rows: OURS-ERROR **3**, OURS-REDUCED **9**,
PAPER-INTERNAL **6**, STATISTICAL **0**, UNPUBLISHED **7**, UNTRACED **7**,
RESOLVED **9**, UNCOMPARED **5**. These are audit-history counts, **not** the
29 current DIFFERS: later verdict changes do not remove historical rows.

## Round 15 additions

Entries graded in round 15 whose miss has an established cause.

| Class | Crate | Ours → paper (native units) | Evidence |
|---|---|---|---|
| PAPER-INTERNAL | `p9-2016-secular-resonance` | 27 → 28 Table 1 coefficients within 5% | 27 of the 28 printed h_k agree with our Eq. (A.8) double integral to within 0.34%. The miss is h_2 at a = 450 AU, e = 0.1: Table 1 prints −0.046, identical to the adjacent h_3; ours is +0.2048, which equals the paper's own closed form (A.9). Separately, Eq. (A.11) as printed has (15/256)(21e²/2 + 1) in the e² e'² cos 2Δϖ term, where the integral and Table 1's h_4 values need (21e²/2 + 21). The entry stays outside. [h_2, h_3 against (A.9)-(A.10)](../crates/p9-2016-secular-resonance/src/multipole.rs), test `low_orders_match_the_papers_closed_forms`; [(A.11)](../crates/p9-2016-secular-resonance/src/multipole.rs), test `a11_needs_21_where_it_prints_1`; [printed table](../crates/p9-2016-secular-resonance/src/published.rs) |

With this row the audit history tracks 47 rows: PAPER-INTERNAL **7**, the
other classes as above.
