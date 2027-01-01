# Hybrid paper-scale audit — 2026-12-31

Baseline: `d978b8b` (depth-20 core, PR #426). Runs are sequential, release
builds, with `RAYON_NUM_THREADS=6`, `RUST_TEST_THREADS=1`, and six-thread
OpenMP/BLAS caps. The dynamics and Kuiper integration loops are serial; the
environment cap does not turn them into six-thread simulations.

A temporary diagnostic at the core report's return emitted each unresolved
retirement. Per-test counts sum those events, separately from boundary
removals and caller-specific collisions. The diagnostic was removed from the
source after the audit executables were built. The original assertions were used for the integrations; the small-count
assertions were subsequently replaced as documented below.

The lead set a three-hour budget per run. Prefixes use the full particle
count, seed and integration step of their corresponding ignored test, but
stop after the stated number of steps. Prefixes are timing probes, not passes
of the ignored test. Estimates use `prefix_seconds * full_steps / prefix_steps`;
later removals and host load can change throughput. They are not measured
completion times or lower bounds on runtime.

Raw outputs and original exit statuses are retained in
[`hybrid-paper-scale/`](hybrid-paper-scale/results.json).

## Tests above budget

| Ignored test | Prefix | Prefix wall time | Full steps | Initial-throughput estimate | Status |
| --- | --- | ---: | ---: | ---: | --- |
| Dynamics: `test_paper_scale_high_i_fraction` | 6,000 particles, 10,000 steps, 3,000 d/step | 25.384 s | 487,000,000 | 343.4 h / 14.3 d | Not run |
| Kuiper belt: `test_paper_scale_narrow_anti_aligned` | 400 particles, 100,000 steps, 3,000 d/step | 29.292 s | 487,000,000 | 39.6 h | Not run |
| Flyby: `paper_scale_table_1` | 34,479 bound tracers, 10,000 steps, 2,500 d/step | 27.729 s | 666,216,000 | 513.2 h / 21.4 d | Not run |

Each prefix had zero unresolved retirements; that is **not** a zero count
for the unexecuted full run. Dynamics retained all 6,000 particles and Kuiper
all 400 at the prefix endpoint. The flyby setup of 50,000 initial particles
cost another 13.858 s, yielding 34,479 bound tracers; 33,351 remained at the
prefix endpoint. For the flyby prefix, snapshots were scheduled at that endpoint to
record the result, rather than storing no post-initial snapshot.

The configurations and ignored-test comments now state that these full-scale
runs have not been executed on the current core. The flyby ignored test is a
report-only run: it contains no numerical assertion against Table 1, so even
a future exit status of zero would not demonstrate agreement with the paper.

## Provenance of older claims

The reviewed git history and repository documentation contain **no completed
full-scale result** for any of the three over-budget tests. This is an absence
of recorded evidence, not proof that nobody ever ran them privately.

- Dynamics: `31e9f13` added an actual integration and ignored full-scale test;
  `196543c` routed Neptune-crossing particles through the hybrid stepper.
  Neither records a completed 6,000-particle/4 Gyr outcome. The 38% high-i
  fraction in the source is labelled as the paper's target. The film ledger
  instead compares the computed secular-to-resonant transition.
- Kuiper belt: `ca3d0bc` implemented the original model; the dated progress
  log records unit tests, not a 4 Gyr run. `31e9f13` introduced the ignored
  alignment regression while correcting the integration. The film's 44 AU /
  100 AU peaks and 0.14% / 3.70% survivor fractions are explicitly published
  values. Its result row is a geometric safe-perihelion bound, not a claim to
  reproduce those long-run populations.
- Flyby: `e057135` explicitly describes reduced-scale default tests and
  ignored paper-scale runs. The long-run fractions in `reference` are labelled
  paper values. The ledger explicitly uses a 5 Myr run and a context-only
  comparison against 10 Myr, not an alleged 4.56 Gyr result.
- Inclined TNOs: there is **no ignored integration test**. The only ignored
  test is a live SBDB refresh behind `sbdb-refresh`; it is not an integrator
  test and was not substituted for the missing paper-scale regression.

No current ledger number for those unexecuted scales was found masquerading
as a completed integration. Historical tolerance-audit measurements are dated
records, not fresh outputs of the current core.

## Within-budget runs

| Test | Wall time | Unresolved | Original result |
| --- | ---: | ---: | --- |
| Dynamics, 100 particles × 50 Myr, P9 and control | 431.315 s | 0 | Pass |
| Radial distribution, 112 encounter windows | 186.755 s | 0 | Pass |
| Radial distribution, three 1200-particle × 10 Myr models | 3311.895 s | 1 (Galaxy only) | Fail: 0.5833% outside old 0.1–0.5% window |

Dynamics produced 10% high-inclination particles and 77% survival with P9,
versus 0% and 94% in the control. This is a 50 Myr result, not the unexecuted
4 Gyr target. The radial scan's updated table is in `tests/paper_scale.rs`.

### Radial full-run reconciliation

| Quantity | Published | Superseded run | Depth-20 run |
| --- | --- | --- | --- |
| Cluster2 implantation, 50–250 au, q > 35 au | 0.34% total | 3/1200 = 0.25% | 7/1200 = 0.5833% |
| Fernández cloud, Cluster1 / Cluster2 | 7.4% / 6.9% | 46 / 45 bodies | 48 / 42 bodies (4.00% / 3.50%) |
| Sedna-like, Cluster1 / Cluster2 | Cluster1: none | 3 / 1 | 2 / 6 |
| Cluster2 biased K–S, 60–200 / 60–500 au | 84% / 82% | 5.6% / 9.6% | 4.28% / 7.25% |

Galaxy / Cluster1 / Cluster2 survival is 34.0% / 35.9% / 35.7%, Neptune
27.97 / 27.86 / 27.85 au. Detached 60–200 au counts are 0 / 0 / 4;
60–500 au counts are 0 / 2 / 7. Galaxy has one unresolved numerical
retirement; neither cluster has one. It is not a physical loss measurement.

The original fixed implantation window was not statistically justified for
three to seven bodies. At the owner's direction it is replaced with the
**exact central 95% Garwood Poisson interval**, separately checking inclusion
of the published mean (1200 × 0.0034 = 4.08) and exclusion of zero. Seven
counts give [2.81436, 14.42268], or [0.23453%, 1.20189%]; three give
[0.61867, 8.76727]. Both include 4.08 and exclude zero. The four-body change
between integrators is of the same order as the signal, not evidence of
precise convergence.

FC 95% intervals are [35.3914, 63.6410] for 48 and [30.2699, 56.7718] for
42, below the paper's expected 88.8 / 82.8 bodies. That miss remains explicit.
For old/new small-count comparisons the test uses an exact two-sided central
conditional equal-rate diagnostic (Binomial with probability 1/2): 3 vs 7
has p = 0.34375; Sedna 1 vs 6 has p = 0.125. Source-zone FC populations and
Cluster1 Sedna-like objects have positive Garwood lower bounds. K–S p-values
are reported rather than constrained to bands around the old seed result.

These Poisson calculations assume independent counts. The same seeds and
correlated particles violate that idealization; old/new tests describe the
counting scale, not a calibrated convergence probability. Single-seed values
are not reproducible better than the Poisson level. Zero-rate exclusion is
conditional on correct classification and no background, not an observational
claim of detection significance. The 10 Myr versus 4.6 Gyr mismatch remains.

The interval implementation in `counting.rs` inverts Poisson tails and is
checked against independent chi-square quantiles. Method references:
[R exact Poisson test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/poisson.test.html)
and [exactci central intervals](https://cran.r-universe.dev/exactci/doc/manual.html).
The revised assertions are replayed against the archived bit-exact end states
by the ordinary `archived_cluster_counts_have_poisson_support` test; the
55-minute integrations were not repeated. The original failed assertion and
its value are preserved here rather than relabelled as a passing run.

### Film and ledger

The film now reads the archived depth-20 full 10 Myr run, replacing its old
four-geometry checkpoint-window readout of 39.8% with the full-stage 4.28%
K–S probability. It labels the archive, shows 7/1200 implantation with its
95% interval, and keeps the paper's 4.6 Gyr comparison context-only. This is
a change of clearly labelled computation scope, not a claim that the old
window calculation produced the new result. The ledger verdict remains
**UNCOMPARED**; the global tally remains 42 match / 40 differ / 32 uncompared.


## Validation

Formatting, Clippy with warnings denied for the affected crates and anim-data,
ordinary release tests, full anim-data regeneration, and all 25 Python film
tests pass. The saved-state statistical test passes without another full
integration. Twelve-frame sheets were inspected for `RadialDistribution2023`
(30.9 s) and `Adds_p9_2023_radial_distribution` (18.7 s); a crowded label was
shortened and the main scene checked again. Sheets on the audit host:
`/tmp/p9astra-round8-sheets/RadialDistribution2023-final.png` and
`/tmp/p9astra-round8-sheets/Adds_p9_2023_radial_distribution.png`.
No full film render was started.
