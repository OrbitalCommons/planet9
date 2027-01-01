# Migrating-planet audit

Sources: [Lu & Laughlin (2022), equations 10–11, 18 and Figure 9](https://arxiv.org/html/2207.11823v1), and numerical parameter facts from [the authors' repository](https://github.com/tigerchenlu98/tilting-uranus). That repository has no licence: no code was copied, translated, or executed. The independent Rust implementation calls the existing p9-core integrator and evaluates the published vector torque.

## Reconstructable inputs and remaining ambiguity

The Figure 9 case has 10 Earth masses, initial a=40 AU, e=0.5, inclination 20 degrees and spin precession constant 5.305 arcseconds/year. The body text gives a peak of 103.49 degrees and final a=445.39 AU; the caption gives 103.46 degrees and 445.4 AU. Both peaks remain reference labels, never integration inputs or optimization targets.

The source's giant-planet parameters (masses in solar units; angles in radians) are:

| body | mass | a/AU | e | i | node | longitude of perihelion |
|---|---:|---:|---:|---:|---:|---:|
| Jupiter | 0.0009548 | 5.2035 | 0.0485 | 0.02275 | 1.7543 | 0.2427 |
| Saturn | 0.00028588 | 9.5407 | 0.05497 | 0.04342 | 1.9827 | 1.612 |
| Uranus | 0.00004366 | 19.19 | 0.04723 | 0.0135 | 1.292 | 2.9834 |
| Neptune | 0.00005151 | 30.075 | 0.0087 | 0.0309 | 2.3 | 0.7728 |
| Planet Nine | 0.00003 | 40 | 0.5 | 20 degrees | 0.017 | 4.311 |

Initial anomalies are zero. REBOUND's default element convention is Jacobi; the Rust input and output conversions use the same convention. The source setup reassigns inclinations relative to the total angular momentum while retaining nodes/perihelia and resetting anomalies, rather than rigidly rotating all vectors. Its Sun is obtained from an undated Horizons query; the historic Sun position/velocity are not archived. Our explicit convention is Sun at the origin when making that inclination reassignment. This is a reproducible setup, not an exact replay of the unpublished Cartesian initial state.

The paper specifies a migration e-folding time of 40 million years. The repository's parameter expression instead gives 100 million years / ln(460/40) = 40.9442223205 million years. These are separately labelled controls; neither is tuned. Migration is the velocity-proportional acceleration u/(2 tau), where u is Planet Nine's Jacobi velocity; subtracting the common centre-of-mass reaction leaves exactly this relative heliocentric kick. Its velocity subflow is integrated exponentially in symmetric half steps.

The source spin orientation is 2.5 degrees from the setup z-axis, not necessarily from Uranus' instantaneous orbit normal. We record that orientation explicitly. The torque uses the exact orbit normal from the paper's vector equation; the source's small-inclination approximation is not copied. The alpha values 5.305 and 0.045 are fixed before any run. There is no alpha optimization or search for a successful realization.

## Numerical method and validation

The existing core democratic-heliocentric WHM evolves all five planets with mutual gravity and an implicit Sun. This differs from the authors' IAS15. The maximum orbital step is recorded per run. Within three summed Hill radii it is reduced to 0.025 times the smaller of the crossing and pair dynamical times. No body is silently retired. The spin is integrated with RK4 using linearly interpolated normals/eccentricities at 100-year intervals, subdivided further to limit the maximum torque turn to 0.01 radians near high eccentricity. Histories are saved every 20,000 years; maxima are tracked at the spin sampling cadence, not inferred from the thinned plot.

A terminating hyperbolic Uranus orbit invalidates the bound-orbit spin model; the run returns its reason and completed duration, and its partial maximum is **not** a 100 Myr prediction. Instability is an outcome of this setup/solver, not evidence that the paper's selected stable realization is impossible. Long-term chaotic paths do not have a demonstrated convergence guarantee.

Independent REBOUND 5.2.5 initial-state conversion agrees with Rust within 3.56e-15 AU and 8.68e-19 AU/day (see `initial-validation.json`). Tests also check Jacobi element recovery, fixed-normal spin invariants, migration's exponential velocity subflow and short-prefix timestep convergence. The validation script uses the public REBOUND library only, not the authors' code.

## Regeneration

Use a per-worktree CARGO_TARGET_DIR. Run `cargo run --release -p p9-2022-uranus-tilt --example migration -- STEP_YR TAU_YR [DURATION_YR] > result.json`. Default duration is 100 million years. Each artifact stores its own settings, termination status, elapsed simulated time and step count. Wall times and source hashes are recorded in `provenance.json`.

To repeat the independent initial conversion check, generate JSON with the example's `--initial` argument, then pass that file to `python check_initial.py initial.json` in an environment with REBOUND and NumPy.

A second independent check (`check_forcing.py`) integrates the same reconstructed initial state for 10,000 years using REBOUND IAS15 with the analytically specified velocity force. Against it, the Rust 0.125-year step differs by 5.07e-5 AU in Planet Nine's semi-major axis, 4.77e-6 AU in Uranus' semi-major axis, 1.95e-6 in eccentricity and 2.71e-6 degrees in inclination. This validates a short prefix, **not** long-term chaotic trajectories. The Python-callback check took 32.25 seconds for 10,000 years; linear extrapolation to 100 Myr would be about 90 hours, so it was not run at that scale under the three-hour run budget.

## Recorded results

| tau (Myr) | maximum orbital step (yr) | completed time (Myr) | status | peak at 5.305 arcsec/yr | wall time (s) |
|---|---:|---:|---|---:|---:|
| 40.000000 | 0.25 | 10.3424 | Uranus osculating orbit unbound; spin model stopped | 124.014566 deg | 59.63 |
| 40.000000 | 0.125 | 100.0000 | completed | 91.723854 deg | 1128.15 |
| 40.944222 | 0.125 | 11.1527 | Uranus osculating orbit unbound; spin model stopped | 94.889067 deg | 128.37 |

The preselected primary comparison is the complete paper-timescale, 0.125-year-step run: **91.723854 degrees versus 103.49 degrees** (103.46 in the caption), an 11.4% miss. Its final P9 semi-major axis is 565.798620 AU versus 445.39 AU. The legacy prescribed spin sweep gave 87.1824 degrees. The film remains DIFFERS. The two interrupted controls do not supply 100 Myr maxima and are never substituted for the primary result. The precise cause of the remaining gap is not isolated: initial-state ambiguity, chaotic orbital histories and a different numerical solver are all present. The failed coarse control prevents a claim of long-time numerical convergence, even though the short independent checks pass.
