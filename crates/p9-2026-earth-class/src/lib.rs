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
//! # The model here: direct N-body ([`nbody`])
//!
//! Test particles, Neptune and Planet X2 are integrated for 4.5 Gyr with
//! the `p9-core` hybrid integrator (Wisdom-Holman, switching to
//! Bulirsch-Stoer inside 3 Hill radii of a massive body, Chambers 1999 —
//! the scheme of the paper's MERCURY). Neptune's scattering, resonance
//! sticking and close encounters with Planet X2 are therefore integrated,
//! and semimajor axes evolve. Followed from the paper:
//!
//! - Planet X2 masses and orbits from Table 1 (ω, Ω and M are not given:
//!   set to 0), present from t = 0;
//! - removal at r > 2400 au with Planet X2 and r > 1000 au in the control
//!   (Section 2.3); no galactic tide or passing stars (Section 2.3);
//! - an encounter that Bulirsch-Stoer cannot resolve (p9-core's
//!   `HybridStepReport`) retires the particle as numerically unresolved,
//!   counted apart from physical removals and left out of the final
//!   population, as `reports/numerics/hybrid-unresolved.md` recommends
//!   ([`nbody::Fate`]); `cargo run` prints the count per model;
//! - final classes of Section 2.3 over a > 50 au, q > 25 au (Table 2
//!   notes), with stable resonant objects (class 1) kept out of the
//!   scattered and detached classes. RESTICK is not available; [`resonance`]
//!   stands in for it: a p:q Neptune resonance (q ≤ 12, order ≤ 100)
//!   whose angle librates in each of three 10 Myr windows ending at 2.5,
//!   3.5 and 4.5 Gyr ("libration longer than 2 Gyr and up to 4.5 Gyr").
//!
//! Where the paper's set-up could not be followed, and why:
//!
//! - **No grainy migration.** The paper migrates the giants from 5.26,
//!   9.2, 18.7 and 24.0 au through a 25-30 au disk of 15,750 massive bodies
//!   (14.5 M⊕) plus ~136,000 test particles, 4-5 months per run on one core
//!   (Sections 2.1, 2.3). That is out of reach here, so the planets start
//!   on their current (J2000) orbits and the distant population starts as
//!   a primordial scattered disk — the set-up of the paper's Control-L7 row
//!   (Lykawka & Ito 2023, Section 2): inclinations from their Eq. 1
//!   (f(i) ∝ sin i exp(-(i - 7°)²/2σ²), σ = 11.7°; our draw has 99.72%
//!   below 45°, theirs 99.70%), q uniform in 30-38 au, and a log-uniform in
//!   50-800 au, our reading of their Figure 1 (the CFEPS-L7 orbit list is
//!   not given in either paper). The paper's Table 2 numbers come from the
//!   migration-built population, whose a distribution is not published.
//! - **Jupiter, Saturn and Uranus averaged.** Measured cost on this
//!   machine: 275 ns per particle-step with all four giants direct at the
//!   0.59 yr step (Jupiter's period / 20; the paper's 0.6 yr with Jupiter at
//!   5.26 au), i.e. ~2100 s of one core per particle per 4.5 Gyr, versus
//!   ~130 s with Neptune direct, J-S-U as an orbit-averaged J2/J4 ring
//!   (`ExtraForce::J2Jsu`) and an 8 yr step. The 4.5 Gyr runs use the
//!   latter; the ignored `cross_check_direct_giants` test compares the two
//!   over 20 Myr (48 particles: 38 vs 37 survivors, RMS |Δ ln a| 0.179 vs
//!   0.166). Particles reaching r < 20 au are removed in this mode (the ring
//!   is not a valid force inside Uranus's orbit).
//! - **Scale.** The paper co-adds 6-10 runs of ~138,500 particles per
//!   model; here 56 particles per model (the same disk, seed 2026, in every
//!   model) take ~11 CPU-hours (4.2 h at 3 threads, 2.2 h at 6 threads on
//!   a loaded machine), leaving only 10-19 objects per model in the Table 2
//!   domain at 4.5 Gyr; no particle is retired as an unresolved encounter.
//!   Statistical errors are therefore large: ±10-12 pp (1σ) on F_hi and
//!   F_ext, ±20-35 pp on F_Si30 (2-6 Sednoids), and a factor ~1.5-2 on
//!   r_sca/det.
//! - No DES survey simulator (Section 4) and no embryo models (Section 3.1).
//!
//! # Result (56 particles per model, 4.5 Gyr; tests/headline.rs)
//!
//! A number is reproduced when it lies within 2σ (binomial or Poisson, as
//! above) of the published one, or for A_i25 when the published median
//! lies in our 95% order-statistic interval.
//!
//! | | published | before (secular, N = 1000) | after (N-body) |
//! |---|---|---|---|
//! | Control F_hi | 3.0% | 0.2% (input tail, untested) | 0/10 ✓ |
//! | Control F_ext | 0.5% | 0.1% | 0/10 ✓ |
//! | Control r_sca/det | 3.7 | 985 | 5/0 = ∞ (P = 0.26 under 3.7; untested) |
//! | #5 F_hi / F_ext | 2.3% / 33.3% | 1.3% / 36.3% | 0/16 ✓ / 25.0% ✓ |
//! | #5 F_Si30 | 88.4% | 93.7% | 3/3 ✓ |
//! | #7 F_hi / F_ext | 7.2% / 59.3% | 3.9% / 41.1% | 0/16 ✓ / 25.0% ✗ (0.42) |
//! | #7 F_Si30 | 74.7% | 80.7% | 2/4 ✓ |
//! | #8 F_hi / F_ext | 38.5% / 64.4% | 31.9% / 41.2% | 21.1% ✓ / 31.6% ✗ (0.49) |
//! | #8 F_Si30 | 20.7% | 9.5% | 2/6 ✓ |
//! | #11 F_hi / F_ext | 16.4% / 49.6% | 5.4% / 31.4% | 0/17 ✓ / 11.8% ✗ (0.24) |
//! | #11 F_Si30 | 56.8% | 79.8% | 1/2 ✓ |
//! | Control A_i25 | 124.4 au | none | none (no detached objects) |
//! | #5 r_sca/det | 0.78 | 1.11 | 0.83 ✓ |
//! | #7 r_sca/det | 0.32 | 1.12 | 2.0 ✗ (6.3, 3.0σ) |
//! | #8 r_sca/det | 0.27 | 1.27 | 0.88 ✗ (3.3, 2.3σ) |
//! | #11 r_sca/det | 0.48 | 1.77 | 2.5 ✗ (5.2, 2.8σ) |
//! | #5 A_i25 | 357.2 au | 392 au | 482 au (239-746, n = 5) ✓ |
//! | #7 A_i25 | 433.0 au | 370 au | 382 au (n = 2, untested) |
//! | #8 A_i25 | 309.5 au | 405 au | 323 au (146-498, n = 4) ✓ |
//! | #11 A_i25 | 447.1 au | 384 au | 243 au (n = 3, untested) |
//!
//! The PX2 #7 row was re-run on its own (the same 56-particle disk, 4.5 Gyr,
//! 2578 s at three threads) and came out particle for particle as above; it
//! is archived in `crates/p9-anim-data/data/p9-2026-earth-class/` and is
//! the film ledger's graded number. There the 4 of 16 extreme objects are
//! graded by their two-sided 95% Clopper-Pearson interval, 7.3%-52.4%,
//! which does not contain the published 59.3%: a miss.
//!
//! Our control's set-up is closer to the paper's Control-L7 row (r_sca/det
//! 4.2, F_hi 1.2%; [`published::CONTROL_L7_R_SCA_DET`]) than to
//! Control-GM; against either, 0/10 high-i objects and 5 scattered to 0
//! detached are within the counting noise.
//!
//! Stable resonant objects (5:2, 7:2, 5:1, 17:2, 23:7, 23:3, 17:3, 36:1)
//! are 3-5 of the 10-19 objects per model and are excluded from r_sca/det
//! and A_i25 as in the paper.
//!
//! What the N-body adds over the secular model: Neptune now scatters the
//! low-q population (it random-walks in a and is lost over Gyr), Planet X2
//! lifts perihelia to 100-430 au and only the i = 30° planet makes high-i
//! and retrograde orbits (i = 61-118°); the control makes no detached
//! object. The extreme-object fractions of the 2 M⊕ models are 2-4 times
//! low, and the cause is the population mix, not the dynamics: of the
//! survivors that started beyond 150 au, 15 of 18 end extreme across the
//! four Planet X2 models, but survivors that started inside 150 au (50 of
//! 68) almost never do (1 of 50), and they dominate the domain. That mix
//! is set by the initial a distribution, i.e. by the migration-built
//! population the paper does not publish, and by our small particle
//! count. The r_sca/det misses of #7, #8 and #11 have the same cause: the
//! scattered class is the stable inner part of our disk, which a planet at
//! q = 200 au does not reach, and the detached class is the handful of
//! survivors that started far out. The secular model this crate used
//! before (still in [`model`]) kept every particle's a fixed and removed
//! anything reaching q < 30 au; the N-body replaces it for every Table 2
//! number.

pub mod model;
pub mod nbody;
pub mod published;
pub mod resonance;

use model::{planet_x2, T_END_YEARS};
use nbody::{Giants, NbodyConfig};
use published::ROWS;

/// Particles per model in the paper-scale N-body run (`cargo run`, the
/// ignored `paper_scale_table2` test): chosen to fit about 2 hours at
/// 3 threads from a 500 Myr pilot; it took ~11 CPU-hours (2.2 h at
/// 6 threads) because more particles survived than the pilot suggested.
pub const N_PAPER: usize = 56;

/// Seed of the initial disk (the same disk is used for every model).
pub const SEED: u64 = 2026;

/// N-body configurations of the five Table 2 rows in [`ROWS`] order:
/// `n_particles` per model for `t_years`, giants represented as `giants`.
pub fn table2_configs(n_particles: usize, t_years: f64, giants: Giants) -> Vec<NbodyConfig> {
    ROWS.iter()
        .map(|row| NbodyConfig {
            giants,
            perturber: row.planet.map(|(m, a, q, i)| planet_x2(m, a, q, i)),
            n_particles,
            t_years,
            seed: SEED,
        })
        .collect()
}

/// The paper-scale configurations: [`N_PAPER`] particles per model for
/// 4.5 Gyr with Neptune and Planet X2 direct.
pub fn paper_scale_configs() -> Vec<NbodyConfig> {
    table2_configs(N_PAPER, T_END_YEARS, Giants::NeptuneDirect)
}
