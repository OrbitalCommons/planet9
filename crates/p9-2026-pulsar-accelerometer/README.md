# Binary-pulsar accelerometer: source-level reconstruction

Wang et al., *Binary-pulsar Timing: A 3D Solar-System Accelerometer and
Unknown-Source Probe*, [arXiv:2609.29162v1](https://arxiv.org/abs/2609.29162).

The original crate used the three fitted vectors and **diagonal** marginal
errors from Table I. That audit remains available, but is not an input to the
new calculation. `ensemble.rs` starts with 26 binary measurements and computes
the timing corrections, Galactic fields, source covariance, fitted vector,
and empirical directional limits using Eqs. 1–6.

## Results and remaining discrepancies

The checked-in `data/million-draw.json` is an actually executed run: 1,000,000
joint realizations, 2,048 equal-area Fibonacci directions, seed 20261231, and
4,096 shared McMillan posterior models drawn from the full published chain
(see "Shared McMillan posterior"). Values are acceleration-equivalent
angular rates, not proper motions of a hypothetical planet.

| Quantity | Published | Before: diagonal Gaussian | After: source ensemble | After / paper |
|---|---:|---:|---:|---:|
| 50% sky, µas/yr | 0.198 | 0.252579 | 0.197732 | 0.99864 |
| 75% sky, µas/yr | 0.262 | 0.338807 | 0.269726 | 1.02949 |
| 100% sky, µas/yr | 0.693 | 0.641116 | 0.724391 | 1.04530 |
| 10 solar masses, 50% sky, pc | 0.391 | 0.346147 | 0.391220 | 1.00056 |
| 10 solar masses, 75% sky, pc | 0.338 | 0.298871 | 0.334964 | 0.99102 |
| 10 solar masses, 100% sky, pc | 0.209 | 0.217266 | 0.204396 | 0.97797 |

With the earlier 512-row third-party subset of the chain the source-ensemble
column read 0.198026, 0.269647, 0.724391 µas/yr and 0.390929, 0.335013,
0.204396 pc. The least-favourable direction is set by Gala2022, so it does not
move with the McMillan draw.

The first three targets are in the abstract/Fig. 1; the reaches are Table II.
All six now pass the **unchanged** 5% limit / 3% reach tolerances. This does not
mean exact replication of the paper's run. The full 12-kpc two-endpoint source
map and matched Gaia comparison are outside this calculation. The local
10-solar-mass reaches use the observer term; the nearest catalogue pulsar is
about 155 pc away, so a source within 0.42 pc has a pulsar/observer force ratio
below approximately `(.42/(155-.42))^2 = 7.4e-6` at central distances.

Table I's means still differ. The computed vectors and component standard
deviations (µas/yr) are:

| Potential | Published mean (X,Y,Z) | Computed mean (X,Y,Z) | Computed standard deviations |
|---|---|---|---|
| MW2014 | (-.072,.060,.300) | (.005953,.013851,.261796) | (.133850,.091925,.166174) |
| Gala2022 | (-.152,.110,.313) | (-.179171,.121641,.331978) | (.131791,.090934,.166059) |
| McMillan2017 | (-.058,.086,.254) | (-.096412,.104628,.275541) | (.153927,.097455,.167616) |

Published standard deviations are (.131,.092,.165), (.129,.091,.165) and
(.147,.096,.167). The two fixed potentials do not use the chain and are
unchanged. For McMillan2017 the 512-row subset gave mean
(-.092951,.103534,.274918) and standard deviations (.151905,.096830,.167394);
the full-chain draw moved the mean by (-.0035,+.0011,+.0006), slightly
further from Table I in every component. The McMillan offset from the published
mean is (-.038,+.019,+.022), or (.26,.19,.13) published standard deviations,
against (.24,.18,.12) before. The posterior sample was therefore not the
cause of the McMillan2017 offset.

All nine standard deviations agree within 5% (the largest is McMillan X,
4.7% high); the means are **not** exact
matches (including the MW2014 X sign). The largest mean difference is about
0.60 of the corresponding published standard deviation. The recovered vector
covariances have substantial off-diagonal terms; they are included in the JSON,
not inferred from Table I. The following missing specifications prevent an
exact attribution of these offsets:

- The paper names the seven replacement timing solutions, but supplies no
  machine-readable adopted scalar table. Reardon 2024 contains DR3 and the
  more precise DR2e columns; Kramer 2021 quotes asymmetric parallax errors and
  both 2.5PN and 3.5PN decay corrections. Our explicit choices are below.
- MWPotential2014 is dimensionless. We use its published implementation's
  8-kpc / 220-km/s normalization while evaluating at the paper's fixed
  `(R0,z)=(8.178 kpc,.0208 kpc)`. The paper specifies this observation position
  but not an alternative normalization or software version. The diagnostic
  10% force rescaling changes the fitted MW X mean from .00145 to -.05627 in
  the 100,000-draw run. This identifies a material sensitivity; it is **not**
  adopted as a fitted normalization or claimed to recover the authors' setting.
- The production random stream and exact adaptive angular tessellation are
  not published. Low-significance inverse-parallax tails make finite-ensemble
  moments sensitive to rare draws. We retain those tails rather than clipping
  distances or replacing them with Gaussian acceleration errors.

A fourth cause listed here earlier, the 512-row third-party subset of the
McMillan chain, is removed: the potentials are now drawn from the full chain,
and Table I did not move toward the paper. How the paper sampled the chain (how
many models, and whether one model is shared by all pulsars in a realization)
is not stated, so the draw is still not the authors' exact potential ensemble.

`data/convergence.json` records fixed-choice diagnostics at 100,000 draws:
4097 versus 8193 force-grid points changes any headline by less than 0.000003
µas/yr; keeping every second posterior model (2048 of 4096) changes it by at
most 0.00127; 512 to 8192 sky directions changes it by at most 0.00167 (0.00311
at 2048); a second seed changes it by
at most 0.00260. Switching to the other published J0437 column changes the
least-favorable limit from .72716 to .71291. Using Kramer's 2.5PN correction
instead changes the median from .19667 to .18796. These are sensitivity tests,
not choices optimized against the targets. An additional million-draw,
8192-direction independent-seed run is in `data/million-draw-independent.json`: limits
(.197569,.270562,.725562), all still within 5%, with all three reaches within
3%. Its largest change from the primary run is .00117 µas/yr.

## Data and exact adoption choices

`data/donlon-final-v3.csv` is the 26-source `v3/binary_only.csv` from
[Donlon's catalogue](https://github.com/thomasdonlon/Empirical_Model_MSP_Spindown_Accels),
commit `6cb4e31f6b2e732f5973b024634507c2e4f59988`. Its own units row is retained; line endings are normalized to LF.
We use `PX`, never its separately curated `DIST`, and recompute Shklovskii
acceleration rather than using `PBDOT_SHK` or `ALOS_PB`. Galactic directions
come from its `GL,GB`. The resulting parallax cuts retain 21 objects above
3 sigma and 17 above 5 sigma, agreeing with the paper's sample checks.

`tools/prepare.py` makes exactly these replacements; all other fields remain
from final-v3:

- **J0437−4715:** [Reardon 2024, Table 1](https://arxiv.org/abs/2407.07132),
  the longer/more precise DR2e column: parallax 6.43 ± .04 mas, orbital period
  5.74104582 ± .00000016 days, decay `(3.7329 ± .0015)e-12`, and proper-motion
  components `(121.4429 ± .0005, -71.4715 ± .0005)` mas/yr. The catalogue's
  GR term is retained. DR3 is a documented alternative, not silently mixed in.
- **J0737−3039A/B:** [Kramer 2021, Table IV and Eq. 47](https://arxiv.org/abs/2112.06795):
  parallax `1.36(+.12,-.10)` mas becomes `1.36 ± .11` for the paper's scalar
  Gaussian sampling prescription; this symmetrization is our stated choice.
  Period .1022515592973 ± 1e-12 days, decay
  `(-1.247920 ± .000078)e-12`, proper motion
  `(-2.567 ± .030, 2.082 ± .038)` mas/yr, and 3.5PN-inclusive GR decay
  `(-1.247827 ± .0000065)e-12`. No unmentioned spin-mass-loss subtraction is
  added to Wang's Eq. 1; the 2.5PN alternative is tested separately.
- **J0613−0200:** [EPTA DR2, Table B.1](https://arxiv.org/abs/2306.16224),
  fitted orbital timing and astrometry: period 1.198512575192 ± 8e-12 days,
  decay `(3.5 ± .2)e-14`, parallax `1.00 ± .05` mas, proper motion
  `(1.837 ± .002, -10.359 ± .006)` mas/yr.
- **J1012+5307:** EPTA DR2 Table B.2, **orbital timing only**:
  period .604672722921 ± 3e-12 days, decay `(5.46 ± .06)e-14`.
- **J1022+1001:** EPTA DR2 Table B.2, **astrometry only**:
  parallax `1.16 ± .08` mas; ecliptic proper-motion components
  `(-15.916 ± .004, -18 ± 4)` mas/yr. The total magnitude and scalar error
  use the norm and first-order independent-error propagation.
- **J1600−3053:** EPTA DR2 Table B.3 period
  `14.3484635 ± .0000002` days and decay `(3.6 ± .3)e-13`, with
  [Reardon 2021 Table A4](https://arxiv.org/abs/2107.04609) parallax `.53 ± .06` mas.
- **J1909−3744:** [Liu 2020 Table 1 / Eq. 6](https://arxiv.org/abs/2009.12544):
  parallax `.861 ± .013` mas, period `1.533449474305 ± 5e-12` days, decay
  `(5.1087 ± .0013)e-13`, proper motion
  `(-9.512 ± .001, -35.782 ± .005)` mas/yr, GR decay `(-2.79 ± .03)e-15`.

The EPTA tutorial `.par` files are **not** the published final-fit tables and
are not used. Total proper-motion errors are propagated from the quoted
components where necessary, then sampled as scalar errors, consistently with
Wang's independent-scalar prescription.

### Shared McMillan posterior

`data/mcmillan-draws.csv` holds 4,096 models drawn from the full posterior
chain: Paul J. McMillan, "MCMC chain of Milky Way gravitational potential
models from McMillan (2017)",
[doi:10.5281/zenodo.6219842](https://doi.org/10.5281/zenodo.6219842), licensed
**CC BY 4.0**. The chain itself (184 MB) is not archived here. Fetch it from
`https://zenodo.org/records/6219842/files/McMillan2017MilkyWayMCMCOutput.csv?download=1`
(183,998,622 bytes, md5 `8613698df17606134739fe669f204d46`, sha256
`a8c2e6899eca0b4be80f13c9394be5912f8c3b447723e136cae63911d34dd780`; both
checked on download, 2026-12-31) and run `tools/draw_chain.py`, which refuses a
file with another md5. The derived table is 445,475 bytes, sha256
`9e90668397a00ea76fc1b92405500689a90abcc0c13346acca7e61815dcdb498`;
`data/mcmillan-manifest.json` repeats all of this with the chain statistics.
Changes from the source: lines selected as below; the seven varied parameter
columns, `N_chain`, `R0`, `v0` and `Kz` copied as text; other columns dropped.

How the lines were drawn. The chain has 499,999 lines standing for 5,731,769
Metropolis-Hastings steps; `N_chain` is the number of steps the walk stayed on
a line, and the chain's README asks that a line be weighted by it and warns
that the chain mixes slowly, so a small part of it should not be sampled. The
draw is systematic in steps: draw k of N is the line holding step
(k + u) S / N, with S the total step count and u = 0.6093856998658774 the first
uniform number from numpy's `default_rng(20261231)` (the seed the ensemble
already used). Each draw is weighted by `N_chain`, and no stretch of more than
1,400 steps is skipped. All 4,096 lines are distinct. The first lines of the
chain show no burn-in transient in the log posterior, and none were cut.

How the size was chosen, from the chain alone and before any pulsar quantity
was computed. Batch means over 64 stretches give an autocorrelation time of
about 13,300 steps for the slowest of the seven parameters and R0, v0, Kz, so
the chain holds only about 430 independent samples and its own means are
uncertain by 1/sqrt(430) = 0.048 standard deviations. For each size on a
doubling ladder, 64 evenly spaced offsets were tried and the worst shift of any
mean from the whole chain was recorded:

| Draws | Worst mean shift (sd) | Worst sd change | Worst correlation change |
|---:|---:|---:|---:|
| 256 | 0.192 | 13.5% | 0.219 |
| 512 | 0.141 | 10.3% | 0.169 |
| 1024 | 0.080 | 5.8% | 0.101 |
| 2048 | 0.064 | 4.2% | 0.070 |
| 4096 | 0.045 | 2.8% | 0.045 |
| 8192 | 0.037 | 2.2% | 0.035 |
| 16384 | 0.020 | 1.3% | 0.020 |

The rule, fixed in `tools/draw_chain.py`, takes the smallest size whose worst
mean shift is below the chain's own 0.048: 4,096. A larger draw would resolve
the chain more finely than the chain resolves the posterior. The archived draw
itself sits within 0.018 standard deviations of every chain mean and within
2.1% of every chain standard deviation.

The crate previously used a 512-row subset taken from a third-party repository
(`itsalissonsilva/26million`, commit `6cc26d28`), because Zenodo was
unreachable at the time. It is no longer used or archived. Its manifest's chain
checksums and chain means agree with the chain as downloaded.

Chain values are already in GalPot's units (solar masses per kpc² and kpc³,
kpc) and are written to the potential file as text. The four disks and two
spheroids, including fixed gas disks, are passed to the author's
[GalPot](https://github.com/PaulMcMillan-Astro/GalPot), commit
`bbb56db68f1a5c2de2259660e04c6a19e1898a4e`. GalPot implements the Dehnen & Binney
(1998) axisymmetric density-to-potential solver; see McMillan (2017),
[doi:10.1093/mnras/stw2759](https://doi.org/10.1093/mnras/stw2759).
It is an external GPL-licensed preparation dependency, not vendored or linked
into the Rust executable. The chain's Solar position and velocity are not
used: Wang fixes the observer position independently of potential parameters.
Regenerating the old 512 grids with this toolchain reproduced the archived
file byte for byte before the draw was replaced.

Each realization samples **one posterior row shared by all sources**. We do
not sample each source's potential independently, invent a covariance, or
replace the posterior with independent Gaussian parameter errors.

## Numerical implementation and regeneration

- MW2014 uses galpy 1.12.2; Gala2022 explicitly uses Gala 1.13.0's
  `MilkyWayPotential2022`. Galactic fields are evaluated along each sight line
  on 8193 log-distance nodes from 1e-6 to 1e12 kpc. A draw outside this range
  fails loudly instead of being clipped.
- For each source, a Gaussian parallax is conditioned on positivity. The same
  inverse-parallax distance enters both timing and differential Galactic
  acceleration. Period, decay, GR correction and total proper motion are
  sampled independently as specified in the paper.
- The fixed potentials have **diagonal source residual covariance**, as the
  paper requires, but their **fitted 3D vector covariance is full**. McMillan
  retains the full 26×26 source covariance. Its inverse is held fixed across
  the GLS realizations. Paired source random streams are reused across models.
- Directional limits use the empirical centered 5th percentile and the
  nonnegative-mean boundary, followed by a pointwise maximum across potentials.
  No Gaussian-width substitution is made.
- The 4,096 McMillan field grids are numerically compressed to 24 basis fields
  with a coefficient row for each **actual joint posterior draw**. This is
  storage compression, not a Gaussian posterior approximation. Every original
  draw/node is checked: maximum combined truncation/f32 error is
  `1.4002e-6` µas/yr. The binary formats are documented in
  `data/mcmillan-fields.json`, with SHA-256 sums; the mean and basis grids
  (`mcmillan-fields.f32`) are little-endian f32, the coefficients
  (`mcmillan-coefficients.f64`) f64. `tools/mcmillan.py` regenerates them in
  about 21 minutes and needs about 8 GB of memory and of temporary disk.

From the repository root (set `CARGO_TARGET_DIR` to a worktree-specific cache):

```sh
cargo run -p p9-2026-pulsar-accelerometer --release
cargo run -p p9-2026-pulsar-accelerometer --release --bin full_ensemble -- 100000 512 /tmp/wang.json
cargo test -p p9-2026-pulsar-accelerometer --release -- --test-threads=6
cargo test -p p9-2026-pulsar-accelerometer --release million_draw_source_ensemble -- --ignored --nocapture --test-threads=6
cargo run -p p9-2026-pulsar-accelerometer --release --bin audit -- /tmp/wang-convergence.json
```

The default binary explicitly prints the archived million-draw result; the
`full_ensemble` binary recomputes it. Its arguments are draws, sky points,
output JSON path, and optional seed. The ignored test actually runs one million
draws; set `P9_WANG_REPORT` to an **absolute path** to save its result. Default
tests also execute a reduced end-to-end run, correlated synthetic GLS,
shared-potential covariance, parallax coupling, empirical-tail boundaries,
and one assertion per headline number.

To regenerate physical force grids, create an isolated Python 3.12 environment,
install `tools/requirements.txt`, clone GalPot at the commit above and run
`make -j1 obj/libPyGalPot.so` in its directory. Then (the first line only to
redraw the posterior models from a freshly downloaded chain):

```sh
python -I crates/p9-2026-pulsar-accelerometer/tools/draw_chain.py /path/to/McMillan2017MilkyWayMCMCOutput.csv write
OPENBLAS_NUM_THREADS=6 python crates/p9-2026-pulsar-accelerometer/tools/prepare.py
OPENBLAS_NUM_THREADS=6 PYTHONPATH=/path/to/GalPot python crates/p9-2026-pulsar-accelerometer/tools/mcmillan.py
```

Rust tests need neither Python nor network access. The preparation scripts use
only the archived catalogue/posterior and cited input values; no output target
or Table-I fitted vector is used to generate a force or residual.
