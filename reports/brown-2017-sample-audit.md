# Brown 2017 membership and its consumers

The previous `BROWN_2017_SAMPLE` was not Brown's ten: it substituted 2000
CR105 and 2015 RX245 for 2014 FE72 and 2013 SY99. Brown (2017),
[Section IV and Figures 1–2](https://arxiv.org/html/1706.04175v1), supplies
membership, **not** an orbital-element Table 1. The corrected reference keeps
the eight existing rows and uses discovery-era published elements for the two
missing members. [Core provenance](../crates/p9-core/data/brown2017/README.md)
records the heterogeneous epochs, barycentric SY99 solution, FE72 semimajor-axis
difference, and later ancillary H values. Correct membership does not make
this Brown's unpublished common-epoch numerical input file.

No paper was found to use exactly the old CR105/RX245 ten. It is therefore
not retained as a competing public sample constant. Those two reference
records remain individually available for explicitly broader catalogues.

## Decide inputs by the consuming paper

A reference control is not the paper's observational sample. Keeping one is
appropriate only when that distinction is explicit; agreement of a control
with a paper's result is not evidence of reproducing the result.

| Consumer | What its paper actually uses | Input decision |
|---|---|---|
| `p9-2016-commensurabilities` | [Table 1](https://arxiv.org/html/1604.06241v1): Sedna, VN112, TG422, GB174, VP113, RF98; JPL epoch JD 2457400.5. | Transcribe those six nominal elements into `sample::INTEGRATED_SIX`; use them in statistics and the film's reduced integration. Film still sets M=0, not a phase-matched reproduction. |
| `p9-2016-constraints` | [Section II / Figure 1](https://arxiv.org/html/1603.05712v2): seven a>227 AU objects, with the six most distant highlighted; seven includes CR105. | Use `BB2016_FIGURE1_SEVEN_REFERENCE` for pole statistics and `BB2016_DISTANT_SIX_REFERENCE` for six-object concentration. These preserve reference fits, not claim an exact epoch. Brown ten remains only an explicitly separate later control. |
| `p9-2016-resonance-prediction` | [Section 2](https://arxiv.org/html/1603.02196v1): Sedna, VP113, VN112 and GB174. | Keep the named four; unchanged. Generic longest-period lookup now correctly returns FE72 and is tested as sorting, not assumed to return Sedna. |
| `p9-2016-secular-resonance` | [Table 1 and phase portraits](https://arxiv.org/html/1605.02473v1): synthetic secular configurations, not Brown's later ten. | Keep synthetic calculations. Restrict the supplementary observed-orbit mechanism test to the original six; remove its unsupported universal claim about every ETNO. |
| `p9-2016-sheppard-etnos` | [Table 3 / Section 4.3.1](https://arxiv.org/html/1608.08772v1): 19 July-2016 MPC objects; the strict q>35 AU cut selects 14. Table 2 supplies six discoveries separately. | Replace the duplicated discovery-plus-later-ten statistic with the 14 unique Table 3 objects. Keep printed q to avoid rounded-e membership changes. The film's earlier stable-six illustration is a different subset, explicitly discussed in Section 4.3. |
| `p9-2017-bias` | [Section IV](https://arxiv.org/html/1706.04175v1): the original six plus FT28, SR349, FE72, SY99. | Correct shared Brown ten. No invented CR105 exception to the a>230 cut. Selection functions and the gap-versus-Rayleigh statistic are separate follow-up work. |
| `p9-2017-resonance-hopping` | [Section II / Table 1](https://arxiv.org/html/1706.06609v1): original six plus FT28 and SR349, with the table's rounded nominal elements. | Use `sample::BECKER_2017_EIGHT`; do not add the later two objects. The aphelion proxy still falsely calls Sedna a hopper. |
| `p9-2018-bp519` | [Table 1 and simulation sets in Table 2](https://arxiv.org/html/1805.05355v1): BP519 uncertainty clones; Table 3 supplies comparison ETNOs. | Main BP519 integration unchanged. Brown-ten mean/offset is an ancillary Brown reference control, not a reconstruction of the paper's comparison catalogue. |
| `p9-2018-chaotic-dynamics` | [Numerical phase-space experiments](https://arxiv.org/html/1712.06547v1): synthetic test particles. | Keep the numerical grid. Correct Brown reference markers are overlays, not the simulated sample. |
| `p9-2018-low-perihelion` | [Section II](https://arxiv.org/html/1808.01248v1): synthetic 200<a<1000 AU, 30<q<40 AU populations. | Keep the labelled 500-AU diagnostic orbit; the Brown median is only an observed-reference cross-check, not the simulation's median. |
| `p9-2018-resonance` | [Initial-condition experiment](https://arxiv.org/html/1809.02594v1): six original distant objects and randomized controls. | Its named six-object filter is unchanged by replacing the other two Brown members. |
| `p9-2019-clustering` | [Section 2 / Figures 1–3](https://arxiv.org/html/1901.07115v1): 14 a>230 AU objects, with object-specific selection functions. | Own 14-row table and four-object OSSOS set remain independent; neither is replaced by Brown ten. This audit does not certify their approximate elements as the frozen 2018 catalogue (the own-table CR105=230 boundary deserves separate audit). |
| `p9-2020-clement-precession` | [Section II.1 / Tables 2–3](https://arxiv.org/html/2005.05326v1): synthetic disks, eight named clone parents; the clustering experiment draws 17 objects. | Transcribe the eight Table 3 (a,q,i) rows for resonance matching and export their precession periods. TG387 lies beyond the finite resonance catalogue and is flagged. The ten-orbit apsidal drift remains a labelled Brown control: Table 3 does not print the angles needed to reconstruct it. |
| `p9-2021-close-encounters` | [Table 2 / Appendix B](https://arxiv.org/html/2102.02220v1): 39 objects and uncertainties. | Already uses its own transcribed table. `data::etno` appears in explanatory text only; unchanged. |
| `p9-2021-napier-critique` | [Table 1](https://arxiv.org/html/2102.05601v1): 14 independent DES/OSSOS/S&T discoveries; RF98 and VP113 excluded from the main comparison. | Existing harmonic-selection calculation is a Brown-ten control, not that survey-selected sample; maintain this explicit limitation. No promotion from control agreement. |
| `p9-2021-orbit` | [Section 2 / Table 1](https://arxiv.org/html/2108.09868v1): its 11-object stable sample. | Existing own-paper sample stays. Brown ten is used only in supplementary KDE tests. |
| `p9-2021-perihelion-gap` | [Section 2 / Tables 1–2](https://arxiv.org/html/2107.06296v1): simulated survey detections over q=40–100 AU and a=40–2000 AU, compared to observed detached objects. | Its later twenty-object workspace census is a reduced comparison, not the 2021 catalogue. Preserve its documented later FE72/SY99 fits and unique membership; explicitly compose its base from named reference objects, rather than quietly change q at the 50-AU boundary. |
| `p9-2024-primordial-alignment` | [Table 1](https://arxiv.org/html/2310.20614v1): three sednoids, VP113, Sedna, TG387. | Film's three-object calculation remains separate (later reference fits). Rename the supplemental ten-object function `brown_reference_precessors`; those ten are not all sednoids. Synthetic forward/back mechanism control is not an observed convergence reproduction. |
| `p9-2024-siraj-orbit` | [Table 1 / Section II](https://arxiv.org/html/2410.18170v1): 51 stable/metastable objects, with 20 above 170 AU used for the calibration anchor here. | Own archived table remains the calibration input. Corrected Brown ten is a deliberately different reference calculation; its 5.53093 Earth masses remains a miss against 4.4. Feeding the anchor back gives 4.4 by construction, not a MATCH. |
| `p9-2025-clustering` | [Section 2](https://arxiv.org/html/2503.07146v1): SBDB a>150 or a+sigma_a>150, sigma_a<=100; 25 uncertainty clones per object. | Brown ten with assumed uncertainties remains a reduced reference test, not the full paper query. Verdict already context-only; no claim that the stability classification has been reproduced. |
| `p9-2025-new-discoveries` | [OF201 Table 1](https://arxiv.org/html/2505.15806v1) and the KQ14 discovery paper: individual new objects and their dynamical histories. | Brown-ten dilution experiment is explicitly an extra reference control, not either paper's significance test. Correct its members and report the new probabilities. |
| `p9-2026-apsidal-clustering` | [Section V](https://arxiv.org/html/2604.25990v1): BB21 11, SCT25 21 and SCT26 25 subsets. | Tuned synthetic 21/25 demonstrations remain labelled; real Brown ten is a different validation sample, not SCT26. |
| `p9-2019-selfgrav-disk` export | [Section III.2 / Table 3](https://arxiv.org/html/1804.06859v1): clones around seven observed orbits; Section III.1 has synthetic phase-space populations. | Keep the synthetic disk calculation; the ten reference precession markers are not the seven-parent clone experiment. |
| `p9-2021-stability` export | [Section III.3](https://arxiv.org/html/2111.00305v1): synthetic a/q grids in restricted three-body and giant-planet experiments. | Keep the analytic boundary; Brown objects are a reference overlay, not the numerical validation grid. Export visible/omitted counts explicitly. |
| `p9-2023-mond-efe` export | [Figures 3–4 and accompanying text](https://arxiv.org/html/2304.00576v1): six stable objects from the 2019 review; spherical directed-vector statistic. | Keep the synthetic tidal-field calculation. The ten-reference, projected unoriented-line comparison is a separate illustration, not the paper's six-object statistic or significance. |
| `p9-2025-perturbation` export | [Appendix D](https://arxiv.org/html/2508.10119v1): planar synthetic a/q grid, random mean anomalies, Sun and circular Neptune. | Keep the resonance-chain calculations; reference precession rows do not replace the simulation grid. |
| `p9-2019-review` export | Review synthesis, with the own-paper numerical ensemble rather than a Brown-ten dynamical integration. | Calls the 2019 clustering crate's separate fourteen-object table; no Brown-ten substitution. The parameter-envelope calculation and export are unchanged. |
| `p9-core` | Shared data/selection mechanisms, not a paper reproduction. | Correct membership, preserve named ancillary records, test source membership and explicit selection-model sensitivity. |
| `p9-rubin-watch` | Live census and historical comparison battery. | Current ledger untouched. Historical Brown controls use corrected ten; independent gap census remains unchanged. |
| `p9-anim-data` | Paper-specific exports plus educational references. | Six-object/Becker inputs follow their crates; Brown controls and educational examples use corrected reference ten. Compare every exported section, not just ledger headline keys. |

`rg` audit includes direct constants, `longitudes_of_perihelion`,
`semi_major_axes`, `data::etno`, and the 2019 sample's consumers. Export-only
uses additionally include stability-2021, MOND-2023, self-gravity-2019,
perturbation-2025, preface and synthesis: these are reference
markers or illustrative calculations, not a license to substitute Brown ten
for a paper's observational input. The before/after export inventory below
must cover these too.

## Verified numerical changes

| Quantity | Published target | Before | After | Interpretation |
|---|---|---|---|---|
| Brown-ten circular R | No identical-fit reference printed | 0.649 (mixed sample) | 0.622241664940 | Correct membership; still heterogeneous reference elements. |
| Brown-ten uniform Rayleigh p | Brown's headline 1.2% is a different, gap statistic | approximately 0.011 | 0.016684112950 | Not a match to 1.2%. |
| Floored-crossing selection null | No published target for this stand-in | 164/4000 = 0.041 | 231/4000 = 0.05775 | Crosses 5%; Monte Carlo SE about 0.00369. Do not retain the old significant verdict. |
| Constraints six-object R | Different published angular-spread metric | approximately 0.84, wrong stable-six subset | 0.802043563847 | Original six distant objects; no claimed agreement to a different metric. |
| Constraints mean-pole tilt / RMS | Paper's 22±6 degrees is not this vector-summary metric | approximately 13.8 / 15.8 degrees, wrong ten | 19.521125 / 11.585675 degrees | Figure 1 seven reference objects. |
| Sheppard combined omega mean / R | approximately 340 degrees, with spread | 344.40 / 0.4501, duplicated 16 | 345.193966 / 0.783542, Table 3 q>35 fourteen | Contemporary sample; strong omega grouping. |
| Sheppard pooled varpi Rayleigh p | Paper discusses bimodal/correlated-angle selection | 0.0477, duplicated 16 | 0.312881145455 | Miss for our old unimodal-significance claim; not a refutation of a different paper test. |
| Siraj calibrated reference mass | 4.4 Earth masses | 5.950424 | 5.530930 | Still DIFFERS; 4.4 on the anchor sample is calibration, not independent inference. |
| Brown control + KQ14, Rayleigh p | No published target for this control | approximately 0.047 | 0.063121404586 | KQ14 alone now crosses the 5% threshold. |
| Brown control + both new objects, R / p | No published target for this control | approximately 0.472 / 0.067 | 0.448098393257 / 0.087901382268 | Dilution persists; no paper significance reproduced. |

The same fixed-seed 4000-draw audit gives crossing-dip p=0.013 → 0.019
and cluster-aligned cosine-lobe p=0.20475 → 0.25625. Only the floored member
crosses the conventional 5% boundary; none is the actual historical survey
selection function.

## Validation and film export inventory

Baseline tests for all 25 identified crates passed. The first corrected-table
run retained failures for inspection. After the paper-specific corrections,
all 25 default suites and doctests pass: **705 passed, 17 ignored**. A new
source-membership regression and a census/export membership regression also
pass separately (707 distinct passing tests); the final bias import change
and perihelion-gap/Rubin-watch suites were retested. Ignored paper-scale/live
SBDB tests were not run for this catalogue audit. In particular, the old
ignored bias test still asks for the wrong joint-Rayleigh comparison to
0.025%; the new export gives 0.17%, outside its factor-three window. The
assertion is not widened here; the separate statistic correction must
replace that invalid comparison. `cargo clippy --release
--all-targets` for all 25 consumers passes with `-D warnings`.

The first complete export changes the commensurabilities verdict from MATCH
(3/3) to DIFFERS (2/3); the fixed 5% excursion gate is unchanged. Whole-film
tallies move **38 match / 25 differ / 56 uncompared** to **37 / 26 / 56**.
VN112 is the crossing case: its maximum excursion falls from 0.141918 to
0.049120 with the Table 1 initial elements. The run remains a reduced 30 Myr,
M=0 diagnostic, not the full paper experiment.

The reduced 2025 stability control now classifies FE72 as unstable: 9 stable,
1 unstable instead of 10/0. Its retained-sample mean becomes 44.75295 degrees
instead of 52.25533. It remains UNCOMPARED because the ten-reference-object,
assumed-uncertainty, short run is not the paper's full catalogue calculation.
The former note that the cut removed nothing is superseded.

A second direct Brown-table consumer in the perihelion-gap **export** was
also removed: it assembled marker objects separately from the crate's
statistics. Both now call `comparison_census()`, preserving all twenty unique
objects and their fits; this prevents duplicate FE72/SY99 markers and missing
CR105/RX245 markers. Its statistics and displayed objects remain unchanged
from the pre-correction baseline.

FE72 falls outside the stability scene's finite a-axis window. Rust supplies
explicit plot membership/counts, and the scene reports the omitted object;
it is not drawn off-frame or silently included in a visible-point tally.

The [machine-readable export inventory](data/brown-2017-export-audit.json)
records input/output SHA-256, every changed scalar or named record, and
array-change counts/maxima. It also lists all unchanged paper sections.
This is a comparison of the same exporter before/after this correction,
not of separately selected headline values. In particular the entire
perihelion-gap export is exactly unchanged.

| Export / consumer | Published comparator or role | Before → after |
|---|---|---|
| Commensurabilities 2016 | 3 unstable; reduced run remains DIFFERS | 3 → 2 unstable; 3 → 4 stable |
| Constraints 2016 | Six-object reference concentration, not published angular spread | R 0.838965 → 0.802044; ten-control R 0.648524 → 0.622242 |
| Bias 2017 | Printed 0.012 is a gap tail, not the current Rayleigh tail | 0.0379175 → 0.0529675; combined Rayleigh control 0.00015 → 0.0017; no new match |
| Resonance hopping 2017 | Paper Table 1 eight; proxy is context only | Sample 10 → 8; proxy hopping count 6 → 4; Sedna false positive remains |
| BP519 2018 | Ancillary Brown reference offset, not clone dynamics | Offset 70.74467° → 69.77731°; post-addition R 0.625463 → 0.603162 |
| Chaotic dynamics 2018 | Interior reference markers, not phase-grid inputs | 7/8 regular → 6/6; synthetic grid unchanged |
| Low perihelion 2018 | Reference median, not simulated population | Median a 326 → 339 AU; chosen 500-AU diagnostic unchanged |
| Clustering 2019 | Own 14-object statistic | Headline unchanged; four `in_2017` membership flags change |
| Self-gravity 2019 | Reference precession markers | CR105/RX245 replaced by FE72/SY99; synthetic disk unchanged |
| Clement 2020 | Paper's 17-object x/y-p/q test is not Brown-control R | Reference chance p 0.0115 → 0.01655; R at 4 Gyr 0.180896 → 0.235762; own Table 3 clone-parent periods added |
| Napier critique 2021 | Harmonic null on reference ten, not survey-selected fourteen | Consistency p 0.203940 → 0.256437; directional-aligned p 0.559372 → 0.650517 |
| Stability 2021 | Reference overlay on analytic boundary | Chaotic 1 → 3 overall; 2 of 9 visible, 1 object beyond plot window |
| MOND 2023 | Reference directions | Directed separation 34.58420° → 33.61683°; unoriented-line mean 36.14372° → 39.65281° |
| Primordial alignment 2024 | Three paper sednoids stay separate | Supplemental Brown-reference time series/markers change; three-object film calculation unchanged |
| Siraj 2024 | 4.4 Earth masses, still DIFFERS | 5.950424 → 5.530930; κ 1.724860 → 1.603210 |
| Clustering 2025 | Paper full-catalogue stability sort is not reduced reference run | 10/0 → 9/1 stable/unstable; mean 52.25533° → 44.75295°; remains context |
| New discoveries 2025 | Extra dilution control, no paper significance target | Both-new R 0.471641 → 0.448098; p approximately 0.067 → 0.087901 |
| Perturbation 2025 | Supplemental reference precession rows | CR105/RX245 replaced by FE72/SY99; primary chain calculations unchanged |
| Apsidal clustering 2026 | Paper 21+4 is not reference 10+2 | Two-sided σ 2.642112 → 2.489845; after additions 1.892328 → 1.760184 |
| Core / preface / synthesis | Educational reference sample and selection controls | Reference R/mean/p, orbit diagrams, precession markers and census-baseline statistics change; vetted ledger sample unaffected |

Source-specific crate outputs absent from the film (Sheppard Table 3,
constraints pole summary, Clement resonance matches) are recorded above and
covered by their consumer tests. Original-six filters (resonance 2018), the
named Malhotra four, and own-table close-encounters/orbit calculations remain
unchanged. The Beust original-six mechanism check still passes.

Historical match/uncompared reports have narrow supersession notes for
commensurabilities, Clement, 2025 clustering and 2026 apsidal clustering.
The two archived Rubin-watch reports retain their historical raw battery
values and now identify the old frozen ten as the wrong Brown membership.

Frame review also caught a pre-existing Siraj caption attributing the model's
assumed 20% distance-prior width to the paper. It now says “our distance
prior” and “calibrated estimate”; the printed paper interval remains separate.

Final validation after merging main through `88d90de` (#480, #483 and
#482): the 25 consumer suites passed (708 tests, 18 ignored), followed by the
updated exporter suite (18 passing, 7 ignored, including one new #482 test).
That is 709 distinct passing tests and 18 ignored across these suites.
Release clippy with `-D warnings`, formatting, the complete Rust film export,
25 Python tests and all 421 narration substitutions pass. The first export
attempt after the concurrent #482 merge was stale and the Python gate
rejected its missing key; a fresh build/export passed. No failed data was
used for the final sheets.

The final merged ledger has **38 match / 27 differ / 54 uncompared**. This
correction itself still moves only commensurabilities from MATCH to DIFFERS;
main's independent resonance and obliquity comparisons account for the
other tally changes. The machine-readable inventory deliberately keeps the
isolated pre-merge baseline so it does not attribute those changes to this PR.

Thirty affected scenes were rendered sequentially at 12 frames each, and
every frame was inspected. Targeted repeats plus two post-merge checks total
41 renders. Local sheets and the frame-review log are under
`/tmp/p9-round11/brown-sheets/` (`<Scene>.png`, `inspection.tsv`). The review
caught FE72-driven orbit overflow, an out-of-range precession marker and
colliding discovery labels; those local layouts now fit. It also corrected
reference-versus-paper wording and wrapped the Siraj sample label without
shrinking its font. The post-merge SelfgravDisk2019 and Scorecard sheets
were inspected against the final export.

Reviewed scenes: `ClementPrecession2020`, `Stability2021`, `Clustering2025`, `ChaoticDynamics2018`, `Commensurabilities2016`, `ResonanceHopping2017`, `SirajOrbit2024`, `Constraints2016`, `Bias2017`, `Bp519Discovery2018`, `LowPerihelion2018`, `Clustering2019`, `SelfgravDisk2019`, `NapierCritique2021`, `PerihelionGap2021`, `MondEfe2023`, `PrimordialAlignment2024`, `NewDiscoveries2025`, `Perturbation2025`, `ApsidalClustering2026`, `P00Hook`, `P04Geography`, `P05Clustering`, `P06Precession`, `P08Herding`, `SynthesisCensus`, `Scorecard`, `Adds_p9_2016_commensurabilities`, `Adds_p9_2024_siraj_orbit`, `Adds_p9_2025_clustering`.

Subsequent statistic correction: the Brown bias row and machine-readable audit
above preserve the sample-only before/after run. The separate
[`p9-2017-bias` audit](../crates/p9-2017-bias/README.md) supersedes its
Rayleigh-versus-gap comparison with the paper's gap statistic (1.3248% versus
1.2%, still DIFFERS); no other sample-audit comparison is changed by that work.
