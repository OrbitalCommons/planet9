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
//! The N-body + DES-survey-simulator results (K-S probabilities 98.7%, 97.1%,
//! 84%, 82%; Table 1 implantation probabilities) are not recomputed. The
//! analytic pieces that turn them into the paper's conclusions are:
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
//!   - Cold Classical mean inclination **<i> = sqrt(pi/2) sigma_i = 2.1°**
//!     for `sigma_i = 1.7°` (Sect. 4).
//!
//! # Simplifications and a noted inconsistency
//!
//! The encounter probability is the Poisson expectation for a uniform-density
//! medium with a Maxwellian relative speed. The paper's Monte Carlo draws
//! masses from a Kroupa IMF without white dwarfs; only the mean mass enters
//! our rate because the focusing term is linear in `M*`, and the geometric
//! term does not depend on it.
//!
//! The paper states both an average density `eta = 100 pc^-3` with
//! T = 10 Myr (Sect. 2 and 5) and `chi = eta T = 10^4 Myr pc^-3` "for our
//! nominal cluster" (Sect. 5). Those differ by a factor of 10. The 25% and
//! 2.5 × 10^4 numbers reproduce with `chi = 10^4`, so that is what we use.

pub mod census;
pub mod cluster;
pub mod des;
pub mod encounter;
pub mod experiment;
pub mod migration;
pub mod nbody;
pub mod populations;
pub mod stars;
