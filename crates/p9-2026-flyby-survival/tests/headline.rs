//! Headline numbers of Dahlen, Edelman & Martin (2026), arXiv:2611.41595.
//!
//! Every simulated number comes from our own restricted-problem flyby
//! ensemble (see the crate docs); the analytic ones from Eqs. 1–10
//! averaged over the same mass and speed distributions. Where ours does not
//! reproduce the published value we assert what the model gives and record
//! the ratio. The default suite runs 20,000 flybys (~5 s); the paper-scale
//! 1,050,040-flyby ensemble is `#[ignore]`d (~6 min on 20 cores).

use std::sync::OnceLock;

use p9_2026_flyby_survival::analytic::{
    cross_section_rate_per_yr, expected_flybys_within, p_at_least_one,
};
use p9_2026_flyby_survival::simulation::{run_ensemble, EnsembleSummary};
use p9_2026_flyby_survival::{AGE_YR, ANALYTIC_A_AU, B_MAX_AU, PAPER_N_RUNS};

const SEED: u64 = 20_261_130;
const N_DEFAULT: usize = 20_000;

fn ensemble() -> &'static EnsembleSummary {
    static E: OnceLock<EnsembleSummary> = OnceLock::new();
    E.get_or_init(|| run_ensemble(N_DEFAULT, SEED))
}

/// Binomial 1σ of a fraction `p` estimated from `n` trials.
fn sigma(p: f64, n: usize) -> f64 {
    (p * (1.0 - p) / n as f64).sqrt()
}

// ---------------------------------------------------------------- Table 1

/// Table 1: expected flybys within d = 50, 500, 1000, 5000 AU over the age
/// of the Solar System (published 0.00423, 0.423, 1.69, 42.3) for
/// n⋆ = 1.12e-17 AU⁻³ and the Eq. 3 Rayleigh speeds (σ = 21 km/s).
/// NOT reproduced: ours is 0.52–0.57 × published at every d. The paper's
/// column scales exactly as d², so it implies ⟨v⟩ ≈ 50.6 km/s, whereas the
/// mean of a σ = 21 km/s Rayleigh distribution is 26.3 km/s; focusing adds
/// the extra ~10% at 50 AU. Tolerance 2% on the ratio (closed form, no
/// sampling noise).
#[test]
fn table1_expected_flybys() {
    for (d, published, ratio) in [
        (50.0, 0.00423, 0.574),
        (500.0, 0.423, 0.525),
        (1000.0, 1.69, 0.523),
        (5000.0, 42.3, 0.520),
    ] {
        let r = expected_flybys_within(d) / published;
        assert!(
            (r / ratio - 1.0).abs() < 0.02,
            "d = {d} AU: ratio {r:.3}, expected {ratio}"
        );
    }
}

/// Table 1, P(d) column: 0.42%, 34.5%, 81.6%, >99.9%. Our N gives
/// P(1000 AU) = 58.7% (ratio 0.72). The bookkeeping check — Eq. 9 on the
/// paper's own N column returns its P column to 0.1 percentage point — is
/// asserted separately so the two are not confused.
#[test]
fn table1_probability_within_1000_au() {
    let p = p_at_least_one(expected_flybys_within(1000.0));
    assert!((p - 0.587).abs() < 0.005, "P(<1 kAU) = {p}");
    for (n, p_pub) in [(0.00423, 0.0042), (0.423, 0.345), (1.69, 0.816)] {
        assert!((p_at_least_one(n) - p_pub).abs() < 1e-3, "bookkeeping {n}");
    }
    assert!(p_at_least_one(42.3) > 0.999);
}

// --------------------------------------------------------- Eqs. 7 and 10

/// Sect. 3.2: Γ ≈ 6.12e-13 yr⁻¹ for the Eq. 7 cross section at a = 500 AU,
/// and P(ejection) ≈ 0.275% (Eq. 10) over 4.5 Gyr. NOT reproduced: ours
/// is 1.81e-12 yr⁻¹ (ratio 2.95), P = 0.81%. σv ∝ M⋆²/v, so Γ hinges on
/// ⟨M⋆²⟩, which depends on the IMF mass limits the paper does not give
/// (0.394 M☉² for our 0.1–10 M☉ Salpeter). Tolerance 1% (closed form).
#[test]
fn eq10_cross_section_rate() {
    let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU);
    assert!(
        (gamma / 6.12e-13 / 2.953 - 1.0).abs() < 0.01,
        "Γ = {gamma:e}"
    );
    let p = p_at_least_one(gamma * AGE_YR);
    assert!((p - 0.0081).abs() < 0.0002, "P = {p}");
    // Bookkeeping: Eq. 9 with the paper's own Γ returns its 0.275%.
    assert!((p_at_least_one(6.12e-13 * AGE_YR) - 0.00275).abs() < 1e-5);
}

// ------------------------------------------------- Sect. 3.1 simulation
//
// The simulated fractions are checked against OUR paper-scale ensemble
// (1,050,040 flybys, seed 20261130, see `paper_scale_ensemble`), with a 3σ
// binomial tolerance for the 20,000-flyby default sample. Each test states
// the published value and the paper-scale ratio ours/published.

/// Assert a default-sample fraction `x` (from `n` trials) agrees with our
/// paper-scale value `full` within 3σ.
fn assert_matches_full(name: &str, x: f64, full: f64, n: usize) {
    let tol = 3.0 * sigma(full, n);
    assert!(
        (x - full).abs() < tol,
        "{name}: {x:.5} vs paper-scale {full:.5} (±{tol:.5}, n = {n})"
    );
}

/// Sect. 3.1: overall ejection rate 0.262% of flybys aimed within 1 kAU
/// (2,756 of 1,050,040). NOT reproduced: ours is 0.728% (7,648 of
/// 1,050,040), ratio 2.78. Stars above 1 M☉ (≈4% of our 0.1–10 M☉
/// Salpeter draws) cause more than half of our ejections, so the rate
/// hinges on the IMF upper limit, which the paper does not state.
#[test]
fn ejection_rate() {
    let s = ensemble();
    assert_matches_full("ejection rate", s.ejection_rate(), 0.007284, s.n_runs);
}

/// Sect. 3.1: clean ejection rate 0.176% (1,848 of 1,050,040). NOT
/// reproduced: ours 0.530% (5,562), ratio 3.01, for the same reason.
#[test]
fn clean_ejection_rate() {
    let s = ensemble();
    assert_matches_full("clean rate", s.clean_rate(), 0.005297, s.n_runs);
}

/// Abstract / Sect. 3.1: messy ejections are 32.9% of all ejections (908
/// of 2,756). NOT reproduced at paper scale: ours 27.3% (2,086 of 7,648),
/// ratio 0.83, a 9σ difference. Same order: about a quarter to a third of
/// ejections disturb the known planets. Our planets are Sun-only test
/// particles (no mutual secular coupling) and our IMF tail adds clean
/// ejections by distant massive stars, both of which lower the share.
#[test]
fn messy_share() {
    let s = ensemble();
    assert_matches_full("messy share", s.messy_fraction(), 0.2727, s.n_ejected());
}

/// Sect. 3.2: 98.5% of messy ejections passed closer to the Sun than to
/// Planet 9, and 91.5% never came within 200 AU of it. Ours 96.0% and
/// 86.2% (ratios 0.97, 0.94): the qualitative claim — messy ejections are
/// solar-side encounters — reproduces.
#[test]
fn messy_ejections_are_sunward() {
    let s = ensemble();
    let n = s.n_messy;
    let closer = s.n_messy_closer_to_sun as f64 / n as f64;
    let beyond = s.n_messy_beyond_200 as f64 / n as f64;
    assert_matches_full("messy closer to Sun", closer, 0.9597, n);
    assert_matches_full("messy beyond 200 AU", beyond, 0.8624, n);
}

/// Sect. 3.2: 31.9% of clean ejections were both sunward and beyond 200 AU
/// of Planet 9. Ours 43.8%, ratio 1.37 (more Solar-like clean ejections
/// from heavier stars).
#[test]
fn clean_ejections_sunward_and_far() {
    let s = ensemble();
    let f = s.n_clean_sunward_and_beyond_200 as f64 / s.n_clean as f64;
    assert_matches_full("clean sunward & far", f, 0.4380, s.n_clean);
}

/// Table 3 (and Table 2's "59.4% of clean ejections came from flybys
/// within the cross section"): clean ejections split P9 59.4%, Solar 32.3%,
/// Hybrid 8.4%. Partly reproduced: same ordering, but ours is 80.3 / 18.7 /
/// 1.0% (ratios 1.35, 0.58, 0.12). The Eq. 6 impact parameter grows as M⋆,
/// so our heavier IMF tail moves ejections into the P9 class.
#[test]
fn table3_clean_subtypes() {
    let s = ensemble();
    let (p9, solar, hybrid) = s.subtype_fractions();
    let n = s.n_clean;
    assert_matches_full("P9 subtype", p9, 0.8034, n);
    assert_matches_full("Solar subtype", solar, 0.1868, n);
    assert_matches_full("Hybrid subtype", hybrid, 0.0100, n);
    assert!(p9 > solar && solar > hybrid);
}

/// Table 2: 22.3% of (non-messy) flybys through the danger cross section
/// ended in a clean ejection (1,097 of 4,927). Ours 31.0%, ratio 1.39 —
/// the paper's point, that most flybys through the cross section do not
/// eject Planet 9, holds.
#[test]
fn table2_cross_section_success() {
    let s = ensemble();
    let n = s.n_p9 + s.n_cross_no_impact;
    assert_matches_full(
        "cross-section success",
        s.cross_section_success(),
        0.3100,
        n,
    );
    assert!(s.cross_section_success() < 0.5);
}

/// Eq. 4 and abstract: P(clean ejection over 4.5 Gyr) ≈ 1.69 × 0.176% =
/// 0.297%, and 0.444% for any ejection. Our model chain (our N(<1 kAU) =
/// 0.884 times our paper-scale rates) gives 0.468% and 0.644% (ratios 1.58
/// and 1.45): the two misses above (N low by 0.52, rates high by ~2.8–3)
/// partly cancel. The paper's conclusion — well under 1%, Planet 9 is
/// robust against post-cluster flybys — reproduces.
#[test]
fn eq4_lifetime_ejection_probability() {
    let s = ensemble();
    let n1000 = expected_flybys_within(B_MAX_AU);
    let clean = n1000 * s.clean_rate();
    let any = n1000 * s.ejection_rate();
    let tol = |p: f64| 3.0 * n1000 * sigma(p, s.n_runs);
    assert!((clean - 0.00468).abs() < tol(0.005297), "clean {clean}");
    assert!((any - 0.00644).abs() < tol(0.007284), "any {any}");
    assert!(any < 0.01);
}

/// Paper scale: 1,050,040 flybys (~6 min on 20 cores). The draws are seeded
/// per run index, so the counts are deterministic; they are the
/// paper-scale values quoted above.
#[test]
#[ignore]
fn paper_scale_ensemble() {
    let s = run_ensemble(PAPER_N_RUNS, SEED);
    println!("{s:?}");
    assert_eq!(s.n_ejected(), 7648);
    assert_eq!(s.n_clean, 5562);
    assert_eq!(s.n_messy, 2086);
    let (p9, solar, hybrid) = s.subtype_fractions();
    assert!((p9 - 0.8034).abs() < 5e-4 && (solar - 0.1868).abs() < 5e-4);
    assert!((hybrid - 0.0100).abs() < 6e-4);
    assert!((s.cross_section_success() - 0.3100).abs() < 5e-4);
}
