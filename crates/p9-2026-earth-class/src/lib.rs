//! Reproduction of Lykawka, Bernardinelli & Horner (2026), "Signatures of an
//! Earth-class Planet in the Distant Solar System", MNRAS (arXiv:2611.39197).
//!
//! # The paper
//!
//! 4.5 Gyr N-body simulations (modified MERCURY, 0.6 yr step; Section 2.3) of
//! grainy Neptune migration through a 25-30 au disk of 1500 Pluto-class
//! bodies plus planetesimals (~14 M⊕), with either primordial scattering
//! embryos (models Emb-*) or a distant Earth-class planet, "Planet X2"
//! (models PX2 #1-#18: 1-2 M⊕, a = 250-500 au, q = 200-250 au, i = 1-30°;
//! Table 1). Surviving objects with a > 50 au and q > 25 au are classified
//! (Section 2.3) as scattered (25 < q < 40 au), detached (q > 40 au), high-i
//! (i > 45°) and extreme (q > 60 au, i > 60°, q > 50 au with i < 20°, or
//! i > 50° with q < 40 au). The paper concludes that a 2 M⊕ planet at
//! a = 350-500 au, q = 200 au, i = 1-15° reproduces the detached, high-i and
//! extreme populations (Section 3.2.5), while embryos are ejected within
//! ~4-38 Myr and change little (Section 3.1.1).
//!
//! # Headline numbers (Table 2, medians over the selected runs)
//!
//! | model | planet | r_sca/det | F_hi | F_ext | F_Si30 | A_i25 |
//! |---|---|---|---|---|---|---|
//! | Control-GM | none | 3.7 | 3.0% | 0.5% | - | 124.4 au |
//! | PX2 #5 | 1 M⊕, 350/200 au, 1° | 0.78 | 2.3% | 33.3% | 88.4% | 357.2 au |
//! | PX2 #7 | 2 M⊕, 350/200 au, 1° | 0.32 | 7.2% | 59.3% | 74.7% | 433.0 au |
//! | PX2 #8 | 2 M⊕, 350/200 au, 30° | 0.27 | 38.5% | 64.4% | 20.7% | 309.5 au |
//! | PX2 #11 | 2 M⊕, 500/200 au, 1° | 0.48 | 16.4% | 49.6% | 56.8% | 447.1 au |
//!
//! Benchmarks used by the paper: r_sca/det ≲ 1 (Section 1) and F_Si30 > 50%
//! (Hu et al. 2025; Section 3.2.4), the latter being why i = 30° is
//! disfavoured. These are in [`published`].
//!
//! # The model here (all numbers below are model outputs)
//!
//! [`model`] is an orbit-averaged (secular) reduction, not the paper's
//! N-body migration run, which took 4-5 months per run (Section 2.3):
//!
//! - initial condition: a scattered disk of test particles, a uniform in
//!   50-600 au, q uniform in 30-40 au, half-normal i (σ = 15°), from
//!   `p9_core::initial_conditions::scattered_disk` (our choice; the paper
//!   builds its distant population by migration from 25-30 au);
//! - forces: the four giant planets as an orbit-averaged J2/J4 ring field and
//!   Planet X2 smeared over its orbit (64-node Gauss ring, 0.01 a_P
//!   softening), with Planet X2's own J2-driven precession; each particle's
//!   angular-momentum and eccentricity vectors evolve under the
//!   orbit-averaged Gauss equations for 4.5 Gyr (RK4);
//! - Neptune acts only as a sink: q < 30 au removes the particle;
//! - semimajor axes are fixed, there are no resonances, no a-diffusion, no
//!   close encounters with Planet X2, and no survey simulator.
//!
//! The five Table 2 rows above are recomputed from this model and printed by
//! `cargo run --release -p p9-2026-earth-class` (1000 particles per model,
//! about 5 min on 20 cores).
//!
//! # Result (N = 1000 per model; tests/headline.rs)
//!
//! Reproduced (±10 pp, or ratio 0.75-1.33): control F_ext (0.1% vs 0.5%);
//! PX2 #7 F_Si30 (80.7% vs 74.7%) and A_i25 (370 vs 433 au); PX2 #8 F_hi
//! (31.9% vs 38.5%) and A_i25 (405 vs 309.5 au, ratio 1.31, marginal);
//! PX2 #11 A_i25 (384 vs 447.1 au); PX2 #5 F_ext (36.3% vs 33.3%), F_Si30
//! (93.7% vs 88.4%) and A_i25 (392 vs 357.2 au). The
//! qualitative findings
//! hold: Planet X2 builds a detached, extreme, low-i Sednoid population the
//! control cannot, and i_P = 30° pushes F_Si30 below the 50% benchmark
//! (9.5%, published 20.7%; 11 pp low, just outside the band).
//!
//! Not reproduced: r_sca/det for every model (control 985 vs 3.7; PX2 #7
//! 1.12 vs 0.32, ratio 3.5; #5 1.11 vs 0.78; #8 1.27 vs 0.27, ratio 4.7;
//! #11 1.77 vs 0.48), F_ext for the
//! 2 M⊕ models (#7 41.1% vs 59.3%, ratio 0.69; #8 41.2% vs 64.4%; #11 31.4%
//! vs 49.6%), F_hi for #7 (3.9% vs 7.2%, a factor 0.54 although inside
//! ±10 pp), #5 (1.3% vs 2.3%, a factor 0.57 although inside ±10 pp) and
//! #11 (5.4% vs 16.4%), and
//! F_Si30 for #11 (79.8% vs 56.8%). The ratio misses trace to the missing
//! Neptune scattering: the paper's scattered population is eroded over
//! 4.5 Gyr and its control detaches objects through resonances, neither of
//! which an orbit-averaged fixed-a model does. The DES survey-simulator
//! comparison (Section 4) and the embryo lifetimes (Section 3.1) are not
//! modelled.

pub mod model;
pub mod published;

use model::{planet_x2, run, survivor_stats, DistantStats, RunConfig, T_END_YEARS};
use published::Table2Row;

/// Particles per model in the paper-scale run (`cargo run`, ignored tests).
pub const N_FULL: usize = 1000;

/// Particles per model in the reduced default test suite.
pub const N_REDUCED: usize = 150;

/// Seed of the initial disk (the same disk is used for every model).
pub const SEED: u64 = 2026;

/// Evolve the initial disk for 4.5 Gyr under the configuration of a Table 2
/// row and return the final statistics.
pub fn reproduce_row(row: &Table2Row, n_particles: usize) -> DistantStats {
    let perturber = row.planet.map(|(m, a, q, i)| planet_x2(m, a, q, i));
    survivor_stats(&run(&RunConfig {
        perturber,
        n_particles,
        t_years: T_END_YEARS,
        seed: SEED,
    }))
}
