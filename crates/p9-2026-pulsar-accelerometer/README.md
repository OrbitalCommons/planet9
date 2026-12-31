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
512 shared McMillan posterior parameter draws. Values are acceleration-equivalent
angular rates, not proper motions of a hypothetical planet.

| Quantity | Published | Before: diagonal Gaussian | After: source ensemble | After / paper |
|---|---:|---:|---:|---:|
| 50% sky, µas/yr | 0.198 | 0.252579 | 0.198026 | 1.00013 |
| 75% sky, µas/yr | 0.262 | 0.338807 | 0.269647 | 1.02919 |
| 100% sky, µas/yr | 0.693 | 0.641116 | 0.724391 | 1.04530 |
| 10 solar masses, 50% sky, pc | 0.391 | 0.346147 | 0.390929 | 0.99982 |
| 10 solar masses, 75% sky, pc | 0.338 | 0.298871 | 0.335013 | 0.99116 |
| 10 solar masses, 100% sky, pc | 0.209 | 0.217266 | 0.204396 | 0.97797 |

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
| McMillan2017 | (-.058,.086,.254) | (-.092951,.103534,.274918) | (.151905,.096830,.167394) |

All nine standard deviations agree within 5%; the means are **not** exact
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
- The full McMillan chain could not be retrieved (Zenodo returned HTTP 429).
  We use a public, residence-weighted 512-row subset with provenance and a
  verified subset checksum. It is not the authors' exact potential ensemble.
- The production random stream and exact adaptive angular tessellation are
  not published. Low-significance inverse-parallax tails make finite-ensemble
  moments sensitive to rare draws. We retain those tails rather than clipping
  distances or replacing them with Gaussian acceleration errors.

`data/convergence.json` records fixed-choice diagnostics at 100,000 draws:
4097 versus 8193 force-grid points changes any headline by less than 0.000003
µas/yr; 256 versus 512 posterior rows changes it by at most 0.00156; 512 to
8192 sky directions changes it by at most 0.00161; a second seed changes it by
at most 0.00297. Switching to the other published J0437 column changes the
least-favorable limit from .72716 to .71291. Using Kramer's 2.5PN correction
instead changes the median from .19747 to .18746. These are sensitivity tests,
not choices optimized against the targets. An additional million-draw,
8192-direction independent-seed run is in `data/million-draw-independent.json`: limits
(.197706,.270298,.725562), all still within 5%, with all three reaches within
3%. Its largest change from the primary run is .00118 µas/yr.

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

`data/mcmillan-draws.csv` and its original manifest are from
[the public subset](https://github.com/itsalissonsilva/26million/blob/6cc26d28ca43d501d2e5a1989a8653486e5899a4/data/processed/galactic/mcmillan-draws.csv),
commit `6cc26d28ca43d501d2e5a1989a8653486e5899a4`. The subset checksum is
`f04b5a20fe970fbb7f483cf06b3ba589a754782c224f43d5ad7cc56feeefbc84`.
The manifest records residence-weighted sampling (512 unique rows, seed 260013)
from Paul J. McMillan's [original posterior](https://doi.org/10.5281/zenodo.6219842),
licensed **CC BY 4.0**. Credit: Paul J. McMillan; subset extraction/unit conversion:
GitHub user `itsalissonsilva`. The original-chain checksum is preserved in the
manifest but could not independently be revalidated while Zenodo was unavailable.

Disk central densities are converted from solar masses/pc² to /kpc², spheroid
densities from /pc³ to /kpc³; scale lengths remain kpc. The four disks and two
spheroids, including fixed gas disks, are passed to the author's
[GalPot](https://github.com/PaulMcMillan-Astro/GalPot), commit
`bbb56db68f1a5c2de2259660e04c6a19e1898a4e`. GalPot implements the Dehnen & Binney
(1998) axisymmetric density-to-potential solver; see McMillan (2017),
[doi:10.1093/mnras/stw2759](https://doi.org/10.1093/mnras/stw2759).
It is an external GPL-licensed preparation dependency, not vendored or linked
into the Rust executable. Subset columns for Solar position/velocity are not
used: Wang fixes the observer position independently of potential parameters.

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
- The 512 McMillan field grids are numerically compressed to 24 basis fields
  with a coefficient row for each **actual joint posterior draw**. This is
  storage compression, not a Gaussian posterior approximation. Every original
  draw/node is checked: maximum combined truncation/f32 error is
  `6.2653e-7` µas/yr. The binary format is documented in
  `data/mcmillan-fields.json`, including its SHA-256; the mean and basis grids
  are little-endian f32, coefficients f64. `tools/mcmillan.py` regenerates them.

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
`make -j1 obj/libPyGalPot.so` in its directory. Then:

```sh
OPENBLAS_NUM_THREADS=6 python crates/p9-2026-pulsar-accelerometer/tools/prepare.py
OPENBLAS_NUM_THREADS=6 PYTHONPATH=/path/to/GalPot python crates/p9-2026-pulsar-accelerometer/tools/mcmillan.py
```

Rust tests need neither Python nor network access. The preparation scripts use
only the archived catalogue/posterior and cited input values; no output target
or Table-I fitted vector is used to generate a force or residual.
