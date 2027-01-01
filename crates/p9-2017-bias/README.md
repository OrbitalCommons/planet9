# Brown (2017): the gap statistic under an approximate survey mask

Source: [arXiv:1706.04175v1](https://arxiv.org/html/1706.04175v1), Sections III–V.
The corrected computation remains **DIFFERS**. It reproduces the statistic and
conditioning rule, not the paper's historical discovery-based null.

## What was wrong

The film compared our joint-Rayleigh control's longitude tail with the paper's
1.2% headline. They are different tests. Section IV defines the two-group gap
as the larger of the second-largest circular spacing and half the largest
spacing. It reports 1,201 exceedances in 100,000 trials; the abstract rounds
this to 1.2%. A later sentence says 1.0%, an internal inconsistency. The
separate ten-object Rayleigh tail in that section is 2.2%.

The old sampler also randomized the parent's argument of perihelion. Section
III holds it fixed, allowing its sign mirror, while varying longitude and
mean anomaly. The new sampler holds the argument fixed up to that mirror;
the analytic perihelion-selection approximation still does not integrate
actual discovery circumstances and orbital phase as the paper did.

The 0.025% combined result is the gap tail times the two-sided argument-sign
probability, under independence. It is not the joint-Rayleigh Monte Carlo
used by the old factor-of-three assertion. That unsupported assertion is
removed and replaced by a source-correct test that records the remaining miss.

## Computed results

One million trials, seed 42, corrected Brown ten from core, inherited mask
parameters unchanged:

| Quantity | Paper | Previous code | Corrected computation |
|---|---:|---:|---:|
| Two-group gap | 118.1 degrees | not computed | 118.2 degrees |
| Gap-tail probability | 0.012 | incorrectly used Rayleigh 0.0529675 | 0.013248 (13,248 exceedances) |
| Rayleigh tail | 0.022 | 0.0529675, both angles randomized | 0.053520, parent argument fixed/mirrored |
| Independent gap × argument-sign product | about 0.00025 | unlike joint-Rayleigh test | 0.000284625 |

The gap Monte Carlo standard error is 0.0001143 (0.01143 percentage points).
The 10.4% excess over the paper lies outside the ledger's unchanged 5% relative
tolerance, including a three-standard-error margin. Seed checks in the
pre-implementation probe gave 0.013069 (2017) and 0.013117 (1706), also misses.
The observed-angle difference reflects reference fits, not a transcription of
Brown's exact input file; see core's `data/brown2017/README.md`.

Nine of ten arguments lie in the hemisphere centred on zero. The computed
two-sided sign tail is 0.021484375. Multiplying it by the gap probability is
explicitly an independence calculation, not an independent reproduction of a
second simulated result. The film grades only the computed gap probability.
The old joint-Rayleigh control remains available under `clustering_test`,
labelled as a supplementary model; its old result is superseded as a paper
comparison.

## What remains missing

The paper constructs one longitude PDF per parent from 1,248 actual KBO
discoveries, with observed position, distance and magnitude. Its survey-proxy
selection includes a > 40 AU and discovery distance > 30 AU; its synthetic
visibility stops at 90 AU. It also corrects the discovery latitude density.
No frozen catalogue or author code was recovered in the source search.

Our mask instead combines analytic Galactic-plane suppression with latitude
penalties and a brightness gate. `REPRODUCTION_NOTES.md` records that these
parameters were tuned earlier to the old joint-Rayleigh output. They are
**not retuned here**, and they are not measured survey completeness. Their
provenance prevents treating a fortuitous numerical agreement as a survey
reproduction. The real discovery catalogue and matching parent orbit fits
are required to deepen this further.

An SBDB `first_obs` date is the first observation used in the orbit solution,
which may be precovery; it must not be silently treated as a discovery epoch.
A contemporary orbital catalogue alone cannot supply the missing survey
positions and depths.

## Implementation and checks

Core supplies `largest_two_circular_gaps`; the crate forms the paper's
half-largest/second-largest statistic. Both the test and film histogram call
the same fixed-parent sampler. The plotted discovery curve normalizes each
parent PDF before averaging, rather than weighting easy parents more heavily.
Rejection is bounded and returns no sample for a zero-support mask.

Tests cover seam/rotation/permutation invariance, duplicate and invalid
angles, two separated groups (large gap despite zero Rayleigh resultant),
fixed-axis sign probabilities, zero-support termination, and the one-million
trial miss. The exporter checks that the histogram and headline use the same
statistic and that histogram mass sums to one. Film validation is recorded
in the pull request.
