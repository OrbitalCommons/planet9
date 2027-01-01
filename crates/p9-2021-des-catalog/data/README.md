# Full DES Y6 extreme-TNO input and exploratory replay

`refresh.py` reads the journal Table 3 archive and pinned public colour release
in memory, selects a>150 AU and q>30 AU, and writes only 16 rows plus source
checksums. It checks equality of all five orbital columns between releases by
MPC designation, not row order. The journal table is barycentric at epoch
2016.0, J2000 ecliptic; the archived Sun state is ERFA epv00 at Julian year
2016.0 TDB. Photometry is journal H_r plus the 2023 public colours. These are
not claimed to be the authors' original unpublished per-object colour inputs.

Sources:
- [Journal Table 3](https://content.cld.iop.org/journals/0067-0049/258/2/41/revision1/apjsac3914_table3.tar.gz).
- [Colour release](https://github.com/bernardinelli/des_tno_catalog/tree/8f254ca30fa0e8fc1576a5a9fad7300124d3b3ee).
- [Y6 §5.2](https://iopscience.iop.org/article/10.3847/1538-4365/ac3914/meta).

The journal contains 812 TNOs plus a Centaur and comet, with 458 new objects;
the preprint had 815 TNOs and 461 new. Both give 16 extreme objects and the
same Kuiper probabilities. RF98, present in our former eight-row hand table,
is absent from this journal release. That old subset and its approximate
photometry are superseded, not a vetted half of the released sample.

## Computation

`cargo run --release -p p9-2021-des-catalog --example replay -- 1000000 2021`
with `RAYON_NUM_THREADS=6` clones each released (a,e,i,H_r) and randomizes
omega, Omega and mean anomaly. Each barycentric clone is converted to a
heliocentric state using the archived Sun state and the Sun+four-giant GM for
barycentric elements. It then calls `p9-2022-des::observed` directly: real
63,853 griz exposures, camera polygons, per-exposure detection efficiencies
and operational linking cuts. Catalogue triplets require gaps below 60 days
at discovery distances up to 50 AU, and 90 days beyond that (§2.8); this
differs from the always-distant Planet Nine case. The first detected epoch
defines discovery distance in this replay; the original run's exact binning
is not archived. A regression distinguishes the near and far cases. The new configurable entry point binds an
epoch and arbitrary band photometry; the old BB21 entry point still binds
its original radius/albedo and solar-colour model. No catalogue outcome flags
or paper probabilities enter the detection calculation.

For each angle the null CDF is an equal-weight mixture of the 16 separately
normalized detected-clone histograms, in one-degree bins. Pooling raw counts
would wrongly weight bright objects more. Observed angles are transformed
through this CDF and scored with core Kuiper V; 100,000 uniform trials give
an empirical p-value. Tests cover the conditional weights and the CDF
transform. Counts and histograms are archived so sparse clones stay visible.

This is an exploratory comparison, not a like-for-like graded reproduction:
the original colour inputs and random realization are unverified; Keplerian
propagation, mean CCD polygons, binned finite clone CDFs and a uniform-null
Monte Carlo p estimator add explicit approximations. The paper refers to its
2020 method (40 million clones per object); the measured 20,000-clone prefix
(with the original distant-only triplet policy) took 17.155 seconds on six threads, implying about 9.5 hours at that
scale, beyond the three-hour per-run budget. The fixed larger run size was
chosen from this timing, before its p-values were known. No value is tuned.

## Fixed-budget result

One million clones per object (16 million total), seed 2021; 100,000 null trials.

| Angle | Paper p | Exploratory replay p |
|---|---:|---:|
| omega | 0.9224 | 0.925331 |
| Omega | 0.9514 | 0.144589 |
| varpi | 0.8788 | 0.937801 |

Detected clones per object range from 115 to 2492. The smallest
conditional sample is sparse; histogram noise is not captured by the 100,000-trial
p-value precision. These are not graded comparisons. The earlier 20,000-clone
prefix was used for timing only and used the distant-only triplet policy.

The run took 1080.706 seconds (18.0 minutes) on six threads amid concurrent
workspace checks. Scaling this measured full run to 40 million clones per
object gives about 12 hours, also outside the three-hour budget.

The node-angle p-value differs substantially (0.1446 versus 0.9514); that gap
is much larger than the uniform-null Monte Carlo counting error. We have not
isolated its cause, and do not attribute it to colours or sampling without a
controlled test. Agreement of the argument-of-perihelion value alone is not
a reproduction. None of these three exploratory p-values rejects isotropy
at 5%, but that shared qualitative conclusion does not establish equality of
the null distributions or the paper's numerical result.

The byte checksums in `replay_provenance.json` identify the executable, inputs
and result. The catalogue fetch recipe was rerun successfully. Only the small
derived catalogue and replay histograms are retained in the repository.

The follow-up [node convention audit](../../../../reports/numerics/des-node/README.md) checks all 16 frames, wrapping, clone angles, exposure indexing and an independent-seed null. It finds no convention bug; the node discrepancy persists, and finite-sample calibration limits are reported explicitly.
