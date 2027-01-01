//! Reproduction of Nesvorný, Bernardinelli, Vokrouhlický & Batygin (2023),
//! "Radial Distribution of Distant Trans-Neptunian Objects Points to Sun's
//! Formation in a Stellar Cluster" (arXiv:2308.11059).
//!
//! # The paper
//!
//! Detached scattered-disk objects (60 < a < 500 au, q > 35 au) seen by the
//! Dark Energy Survey have a more radially extended semimajor-axis profile
//! than Neptune-migration models produce. The authors run 4.6 Gyr
//! simulations (one million planetesimals each, ~500 h on 2000 cores) with a
//! Plummer birth cluster and find that the DES profile is matched only when a
//! particularly close stellar encounter occurred (0.17 M_sun at d ≃ 175 au,
//! the Cluster2 run). They then ask how likely such an encounter is, and turn
//! that into a constraint `chi = eta T ≳ 10^4 Myr pc^-3` on the birth cluster.
//!
//! # What is reproduced
//!
//! Two layers: a reduced N-body experiment (below), and the analytic pieces
//! that turn the paper's simulations into its conclusions:
//!
//! - [`encounter`]: Maxwell-averaged, gravitationally focused encounter rate
//!   using the paper's encounter recipe (`<v> ~ 1 km/s`, Maxwellian scale
//!   `sqrt(2) <v>`, `<M*> = 0.38 M_sun`, Sect. 2).
//!   - **P(d < 200 au in 10 Myr) = 25%** for `chi = 10^4 Myr pc^-3` (Sect. 5,
//!     from their random encounter generation; "consistent with a simple
//!     estimate ... based on the n sigma v argument").
//!   - **chi > 2.5 × 10^4 Myr pc^-3** for a 50% chance (Sect. 5).
//! - [`cluster`]: Plummer reference cluster (M = 1200 M_sun, r_P = 0.35 pc).
//!   - **Central density eta_c = 1.7 × 10^4 pc^-3** (Sect. 2), from
//!     `3 N / (4 pi r_P^3)` with `N = M / <M*>`.
//!   - **N ≳ 2500 stars** or **r_P ≲ 0.14 pc** for the 50% chance at
//!     T = 10 Myr (Sect. 5). N scales linearly; for r_P we use
//!     `eta ∝ r_P^-3`, which gives 0.26 pc, not 0.14 pc (ratio 1.84). The
//!     paper's 0.14 = 0.35 / 2.5 is a linear rescaling of r_P; a Plummer
//!     density does not scale that way. Reported, not tuned.
//! - [`populations`]: Table 1 bookkeeping in Sect. 3.
//!   - Oort fraction without cluster **≃ 3%** and Fernández-cloud fraction
//!     with cluster **≃ 7%** (4–30 au source).
//!   - Cluster2 Fernández / Oort cloud masses **≃ 1.3 / ≃ 1 M_earth** from
//!     20 M_earth in 20–30 au; **(5 ± 2) × 10^8 / (4 ± 2) × 10^8** D > 10 km
//!     bodies from 8 × 10^9; inner SDOs **(2.4–4) × 10^7**.
//!   - Cold Classical mean inclination **`<i> = sqrt(pi/2) sigma_i` = 2.1°**
//!     for `sigma_i = 1.7°` (Sect. 4).
//!
//! # The N-body experiment
//!
//! The paper integrates 10^6 planetesimals for 4.6 Gyr in each of three
//! models (Galaxy, Cluster1, Cluster2). Here ([`experiment`], [`nbody`],
//! [`migration`], [`stars`], [`census`], [`des`]) the same three models are
//! integrated through the 10 Myr cluster stage only, with 1200 planetesimals
//! at 4–30 au, the four giant planets, Neptune migrating from 24 au
//! (tau = 10 Myr), the Plummer tide, the Galactic tide, and stars drawn from
//! the Sect. 2 encounter recipe as hyperbolae about the Sun. The step is a
//! shared hybrid symplectic step from `p9-core` (Kepler drift, planet
//! kicks, changeover, Bulirsch–Stoer close encounters).
//!
//! The full run is behind `#[ignore]` (`tests/paper_scale.rs`, 55.2 min on 6
//! threads). Its new end states are archived in `data/depth20_*_10myr.csv`.
//! The historical Cluster1 checkpoint at t = 5.15 Myr remains in `data/`,
//! which the default suite (`tests/encounter_window.rs`) re-integrates
//! through the closest encounter for several distances and geometries.
//!
//! | quantity | paper | here |
//! |---|---|---|
//! | Fernández cloud, Galaxy, q > 35 au | 0.39% (at 4.6 Gyr) | 0 (at 10 Myr) |
//! | Fernández cloud, Cluster1 | 7.4% | 4.00% (48/1200; ratio 0.54) |
//! | Fernández cloud, Cluster2 | 6.9% | 3.50% (42/1200; ratio 0.51) |
//! | Cluster2 detached SDOs, 50–250 au | 0.34% total | 0.583% (7/1200); 95% Poisson interval 0.235–1.202% |
//! | detached SDOs with no close star | too few at a > 100 au | none at 10 Myr |
//! | K-S vs DES, Cluster2, 60–200 au | 84% | 4.28% (10 Myr full run); 4.73% (16-geometry window) |
//! | K-S vs DES, Cluster2, 60–500 au | 82% | 7.25% (10 Myr full run); 7.84% (16-geometry window) |
//! | best encounter distance | 175 au (the one tried) | 75–175 au not separated; 500 au excluded |
//! | Cold Classical delta i | ∼ 1° | 0.78° |
//! | P(d < 200 au), Monte Carlo of the recipe (the film ledger's graded number) | 25% | 24.0% |
//!
//! The table uses the depth-20 integrator audit of 2026-12-31 (`d978b8b`).
//! It supersedes the old full-run implantation count 3/1200 (0.25%), FC
//! counts 46/45 (3.83%/3.75%), Sedna-like counts 3/1, and K-S probabilities
//! 5.6%/9.6%. The old four-geometry checkpoint-window film readout (39.8%)
//! is also superseded by the archived full 10 Myr run, not relabelled as one.
//! There was one unresolved retirement in Galaxy and none in either cluster;
//! that retirement is numerical, not evidence of physical clearing.
//!
//! Single-seed population values are not reproducible better than the Poisson
//! counting level. The change from three implants to seven is of the same
//! order as the signal. Central 95% Garwood intervals for both counts include
//! the paper's 0.34% and exclude zero. The tests use these named intervals,
//! and conditional equal-rate count diagnostics, instead of narrow fixed
//! percentage windows. Independent-Poisson assumptions are a counting-scale
//! approximation: common seeds and correlated tracer dynamics prevent these
//! checks from proving integrator convergence. The FC deficit remains outside
//! the 95% intervals. Sedna-like objects in Cluster1 still miss the paper's
//! absence. Neither counting test repairs the 10 Myr versus 4.6 Gyr mismatch.
//!
//! What does not reproduce, and why:
//!
//! - The Fernández cloud fractions are about half the published ones. The
//!   run stops at 10 Myr with Neptune at 27.9 au and 35% of the disk still
//!   bound, and it has one encounter history; the paper's list of
//!   encounters (Fig. 3) and the stellar mass table it draws from (Heisler
//!   et al. 1987) are not published in usable form. Our Kroupa draw has mean
//!   mass 0.361 M_sun against the quoted 0.38.
//! - The K-S probabilities. The biased model has an effective sample of
//!   4–10 bodies, lacks the resonant dropouts that Stage 2 migration
//!   (tau = 30 Myr) leaves below 100 au, and the star's speed and
//!   orientation are not published. The paper's Galaxy and Cluster1
//!   probabilities (1.3%, 2.9%) cannot be formed at all: those models have
//!   no detached SDOs in the box at 10 Myr.
//! - Footnote 6 (no Sedna-like orbits in Cluster1): ours has 2, Cluster2 6.
//! - Oort cloud fractions need the 4.6 Gyr Galactic stage.
//!
//! # The DES sample
//!
//! The DES six-year TNO catalogue is public (Bernardinelli et al. 2022,
//! `github.com/bernardinelli/des_tno_catalog`, CC BY 4.0); its 213 objects
//! with a > 50 au are in `data/des_y6_tnos_a50.csv`. The paper's cuts give
//! 92 / 100 / 34 objects against the 92 / 99 / 31 of Figs. 8–10. What is
//! missing is the survey simulator's input: DESTNOSIM replays the DES
//! exposure history, which its repository holds as git-lfs objects and
//! which is not ported. [`des`] substitutes the footprint and r-band depth
//! from `p9-core` with the paper's size distribution.
//!
//! # Two inconsistencies, settled
//!
//! The encounter probability is the Poisson expectation for a uniform-density
//! medium with a Maxwellian relative speed. The paper's Monte Carlo draws
//! masses from a Kroupa IMF without white dwarfs; only the mean mass enters
//! the rate because the focusing term is linear in `M*`, and the geometric
//! term does not depend on it. [`stars::mc_close_encounter_probability`]
//! checks that by drawing the recipe directly.
//!
//! **chi.** The paper states both an average density `eta = 100 pc^-3` with
//! T = 10 Myr (Sect. 2 and 5) and `chi = eta T = 10^4 Myr pc^-3` "for our
//! nominal cluster" (Sect. 5). Those differ by a factor of 10. Everything
//! downstream uses `chi = 10^4` (`eta = 10^3 pc^-3`): the 25%, the
//! 2.5 × 10^4 threshold, N ≳ 2500, and the hundreds of encounters inside
//! 0.1 pc in Fig. 3 (746 expected at 10^3 pc^-3, 75 at 100). The Plummer
//! density at the Sun's orbit is 1.55 × 10^3 pc^-3 for N = 1000.
//! `eta = 100 pc^-3` enters no number we could find; it is about the mean
//! density of the cluster's 3158 stars within 2 pc (our reading, not the
//! paper's statement).
//!
//! **r_P.** The paper's 0.14 pc is 0.35 / 2.5, the one-for-one trade between
//! N and size of its Eq. (1). A Plummer density scales as `r_P^-3`, which
//! gives 0.26 pc (ratio 1.84). The tests assert 0.26 and record the miss;
//! no other number depends on r_P.

pub mod census;
pub mod cluster;
pub mod counting;
pub mod des;
pub mod encounter;
pub mod experiment;
pub mod migration;
pub mod nbody;
pub mod populations;
pub mod stars;
