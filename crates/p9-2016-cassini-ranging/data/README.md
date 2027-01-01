# Conditional fit to later Cassini normal points

The observed residual table is canonical in ../../p9-core/data/cassini/. It contains the 623 Di Ruscio et al. (2020) INPOP19a normal points, not the 2016 INPOP15b residual set. No duplicate table is stored here. The original JPL file was inspected: it contains corrected round-trip light times and spacecraft-relative states, **not residuals**. We do not build a DSN data-reduction pipeline or treat those times as residuals.

The geometry grid is independently generated from the cached JPL DE421 kernel using the public starfield library: heliocentric ecliptic J2000 Earth and Saturn-barycentre states (AU, AU/day), every half day from 2006-01-01 to 2018-01-01. Source kernel and derived checksums are in source.json. Run the geometry example to regenerate it. No kernel is archived or downloaded by tests.

## What is fitted

For each fixed 10-Earth-mass Planet Nine direction on the Fienga Table 1 orbit, integrate its differential acceleration on Earth and Saturn, including each planet's solar gravity Jacobian acting on the displacement. This is a first-order variational response around the DE421 trajectories. It includes Earth's response and the changing Earth-Saturn line of sight, rather than taking Earth to be the Sun. The distant P9 position is held fixed across the observation span.

Project twice the one-way range displacement into the provider's **two-way metre** convention. Fit 12 Earth/Saturn initial-state nuisance corrections and one common range bias by a scaled SVD (relative cutoff 1e-10). The residual convention is observed minus computed: a positive model range perturbation is subtracted from the tabulated residual. The scalar diagnostic is RMS after nuisance projection, not a calibrated chi-square or probability.

No per-point uncertainties are present. The default gives every normal point equal weight. A separately labelled sensitivity run gives each represented data group equal total weight, and another limits the later reduction to epochs through 2014.4. Neither is tuned to the paper's preferred direction.

This is **not** the global INPOP refit. It omits the other planet/asteroid/TNO mass adjustments, mutual-planet variational couplings, tracking-arc covariance and relativistic parameters. DE421 supplies the response geometry while the observed residuals are relative to INPOP19a. Neither the old INPOP15b observations nor their adjustment normal matrix is reconstructed. The result is contextual; closeness to 117.8 degrees is not credited as a reproduction of the 2016 inference.

## Numerical checks

Cubic Hermite interpolation uses both positions and velocities. Linear ephemeris interpolation was rejected: near-degenerate state nuisance modes amplified its error enough to move the best direction. With Hermite interpolation, halving RK4's step from 0.5 to 0.25 days leaves the one-degree-grid best direction unchanged and changes the best RMS by less than 1e-5 metres. An independent NumPy matrix calculation agrees with Rust to below 1e-5 metres. Tests also check zero-mass response, mass scaling, and the removal of fitted nuisance modes.

Regeneration: cargo run --release -p p9-2016-cassini-ranging --example geometry > data/geometry.csv, then the observed_fit example produces the three conditional fits. Use the per-worktree CARGO_TARGET_DIR. See validation.json for explicit settings and results.

## Recorded results

The paper gives 117.8 degrees (+11/-10), while the superseded geometric proxy gives 135.5 degrees. On all 623 later normal points the new conditional fit gives **119 degrees**, with two-way RMS falling from 4.570364 to 4.366298 metres. Equal total weights for the three groups give 120 degrees; restricting the later reduction to the 607 epochs through 2014.4 gives **102 degrees**, with RMS falling from 4.044614 to 3.850305 metres. The source data window matters, so the close 119/117.8 agreement is not a ledger MATCH. The entry is now UNCOMPARED.

The independent check can be repeated with `python check_fit.py 0.5`, `python check_fit.py 0.25`, or the optional second argument `equal_groups` / `through_2014`. It uses NumPy and Astropy; its two-body variational equations and matrix projection are independent of the Rust implementation. It does not execute any author code. `validation.json` records the results and settings. The fixture generator was rerun and its output is byte-identical to the archived geometry.
