//! Headline numbers of Dahlen, Edelman & Martin (2026), arXiv:2611.41595.
//!
//! Every simulated number comes from our flyby ensemble (see the crate
//! docs): Planet 9 a tracer through the exact Sun–star hyperbola, the known
//! planets integrated with their mutual gravity whenever Planet 9 is
//! ejected.
//!
//! The headline is the paper's STATED population, [`Population::STATED`]
//! (Rayleigh σ = 21 km/s, Salpeter; the mass limits are not given, we use
//! 0.1–10 M☉). Its numbers mostly miss, and each test asserts what it
//! gives and the ratio to the published value. A separate, clearly
//! labelled section tests [`Population::CAPPED_1MSUN`]: an INFERRED
//! population (Salpeter cut at 1 M☉), chosen after seeing the statistics,
//! that would come close to the published numbers. It is not what the
//! paper states.
//!
//! Each published number is compared with OUR PAPER-SCALE value (1,050,040
//! flybys, seed 20261130, the `#[ignore]`d `paper_scale_*` tests) with a
//! 3σ tolerance that combines the binomial (counting) errors of the
//! paper's sample and ours. Separately, the default 20,000-flyby samples
//! (about a minute) are checked against our paper-scale values within
//! their own 3σ, so the default suite computes the same numbers at reduced
//! scale.

use std::sync::OnceLock;

use p9_2026_flyby_survival::analytic::{
    cross_section_rate_per_yr, expected_flybys_within, geometric_flybys_within, implied_speed_kms,
    p_at_least_one,
};
use p9_2026_flyby_survival::sampling::Population;
use p9_2026_flyby_survival::simulation::{run_ensemble, EnsembleSummary};
use p9_2026_flyby_survival::{AGE_YR, ANALYTIC_A_AU, B_MAX_AU, PAPER_N_RUNS};

const SEED: u64 = 20_261_130;
const N_DEFAULT: usize = 20_000;
const N_FULL: f64 = PAPER_N_RUNS as f64;

/// Counts out of 1,050,040 flybys.
struct Counts {
    ejected: f64,
    clean: f64,
    messy: f64,
    p9: f64,
    solar: f64,
    hybrid: f64,
    cross_no_impact: f64,
    messy_sunward: f64,
    messy_beyond_200: f64,
    clean_both: f64,
}

impl Counts {
    fn cross(&self) -> f64 {
        self.p9 + self.cross_no_impact
    }
}

/// Published (Sect. 3.1–3.2, Tables 2 and 3). The Sect. 3.2 percentages
/// (98.5%, 91.5%, 31.9%) are turned into counts of the messy / clean totals.
const PUBLISHED: Counts = Counts {
    ejected: 2756.0,
    clean: 1848.0,
    messy: 908.0,
    p9: 1097.0,
    solar: 596.0,
    hybrid: 155.0,
    cross_no_impact: 3830.0,
    messy_sunward: 0.985 * 908.0,
    messy_beyond_200: 0.915 * 908.0,
    clean_both: 0.319 * 1848.0,
};

/// Ours, [`Population::STATED`] (`paper_scale_stated_population`).
const STATED: Counts = Counts {
    ejected: 7582.0,
    clean: 5538.0,
    messy: 2044.0,
    p9: 4529.0,
    solar: 956.0,
    hybrid: 53.0,
    cross_no_impact: 10106.0,
    messy_sunward: 1970.0,
    messy_beyond_200: 1786.0,
    clean_both: 2387.0,
};
const STATED_CLEAN_RESONANCE_BROKEN: f64 = 655.0;
const STATED_MESSY_SUN_ONLY: f64 = 2034.0;
const STATED_LABEL_CHANGED: f64 = 496.0;

/// Ours, INFERRED [`Population::CAPPED_1MSUN`] (`paper_scale_capped_1msun`).
const CAPPED: Counts = Counts {
    ejected: 3325.0,
    clean: 2170.0,
    messy: 1155.0,
    p9: 1656.0,
    solar: 457.0,
    hybrid: 57.0,
    cross_no_impact: 5570.0,
    messy_sunward: 1135.0,
    messy_beyond_200: 997.0,
    clean_both: 699.0,
};
const CAPPED_CLEAN_RESONANCE_BROKEN: f64 = 223.0;
const CAPPED_MESSY_SUN_ONLY: f64 = 1151.0;
const CAPPED_LABEL_CHANGED: f64 = 190.0;

fn stated_ensemble() -> &'static EnsembleSummary {
    static E: OnceLock<EnsembleSummary> = OnceLock::new();
    E.get_or_init(|| run_ensemble(N_DEFAULT, SEED, &Population::STATED))
}

fn capped_ensemble() -> &'static EnsembleSummary {
    static E: OnceLock<EnsembleSummary> = OnceLock::new();
    E.get_or_init(|| run_ensemble(N_DEFAULT, SEED, &Population::CAPPED_1MSUN))
}

/// Binomial 1σ of a fraction `p` estimated from `n` trials.
fn sigma(p: f64, n: f64) -> f64 {
    (p * (1.0 - p) / n).sqrt()
}

/// 3σ tolerance on the difference of two fractions `k1/n1` and `k2/n2`.
fn tol3(k1: f64, n1: f64, k2: f64, n2: f64) -> f64 {
    3.0 * (sigma(k1 / n1, n1).powi(2) + sigma(k2 / n2, n2).powi(2)).sqrt()
}

/// Whether our paper-scale fraction `k/n` reproduces the published `kp/np`.
fn reproduces(k: f64, n: f64, kp: f64, np: f64) -> bool {
    (k / n - kp / np).abs() < tol3(k, n, kp, np)
}

/// Our paper-scale fraction `k/n` over the published `kp/np` is `ratio`
/// (to 0.005), and it is outside the 3σ counting tolerance: a documented
/// miss.
fn assert_miss(name: &str, k: f64, n: f64, kp: f64, np: f64, ratio: f64) {
    let r = (k / n) / (kp / np);
    assert!(
        (r - ratio).abs() < 0.005,
        "{name}: ratio {r:.4}, recorded {ratio}"
    );
    assert!(!reproduces(k, n, kp, np), "{name} now reproduces");
}

/// The default-sample fraction `x` (from `n` trials) agrees with our
/// paper-scale value `full` within 3σ.
fn assert_matches_full(name: &str, x: f64, full: f64, n: usize) {
    let tol = 3.0 * sigma(full, n as f64);
    assert!(
        (x - full).abs() < tol,
        "{name}: {x:.5} vs paper-scale {full:.5} (±{tol:.5}, n = {n})"
    );
}

/// Check a default 20,000-flyby sample against paper-scale counts `c`.
fn assert_sample_matches(s: &EnsembleSummary, c: &Counts) {
    assert_matches_full(
        "ejection rate",
        s.ejection_rate(),
        c.ejected / N_FULL,
        s.n_runs,
    );
    assert_matches_full("clean rate", s.clean_rate(), c.clean / N_FULL, s.n_runs);
    assert_matches_full(
        "messy share",
        s.messy_fraction(),
        c.messy / c.ejected,
        s.n_ejected(),
    );
    let n = s.n_messy;
    let closer = s.n_messy_closer_to_sun as f64 / n as f64;
    let beyond = s.n_messy_beyond_200 as f64 / n as f64;
    assert_matches_full("messy sunward", closer, c.messy_sunward / c.messy, n);
    assert_matches_full("messy beyond 200", beyond, c.messy_beyond_200 / c.messy, n);
    let both = s.n_clean_sunward_and_beyond_200 as f64 / s.n_clean as f64;
    assert_matches_full("clean both", both, c.clean_both / c.clean, s.n_clean);
    assert_matches_full(
        "cross-section success",
        s.cross_section_success(),
        c.p9 / c.cross(),
        s.n_p9 + s.n_cross_no_impact,
    );
    assert_matches_full(
        "cross-section share",
        s.clean_cross_fraction(),
        c.cross() / N_FULL,
        s.n_runs,
    );
    let (p9, solar, hybrid) = s.subtype_fractions();
    assert_matches_full("P9 subtype", p9, c.p9 / c.clean, s.n_clean);
    assert_matches_full("Solar subtype", solar, c.solar / c.clean, s.n_clean);
    assert_matches_full("Hybrid subtype", hybrid, c.hybrid / c.clean, s.n_clean);
}

// ---------------------------------------------------------------- Table 1

/// Table 1: expected flybys within d = 50, 500, 1000, 5000 AU over 4.5 Gyr
/// (published 0.00423, 0.423, 1.69, 42.3). NOT reproduced: N = n⋆⟨σv⟩t
/// over the Eq. 3 Rayleigh (σ = 21 km/s, ⟨v⟩ = 26.3 km/s) is 0.52–0.57 ×
/// published at every d. The published column scales exactly as d² (no
/// focusing) and implies a single speed of 50.6 km/s; no standard reading
/// of σ = 21 km/s gives that (Maxwellian ⟨v⟩ 33.5, flux-weighted Maxwellian
/// 39.5, three Rayleigh components 49.4 km/s). The paper does not say
/// which speed it used in Eqs. 1–2. Tolerance 2% on the ratio (closed form).
#[test]
fn table1_expected_flybys() {
    for (d, published, ratio) in [
        (50.0, 0.00423, 0.574),
        (500.0, 0.423, 0.525),
        (1000.0, 1.69, 0.523),
        (5000.0, 42.3, 0.520),
    ] {
        let r = expected_flybys_within(d, &Population::STATED) / published;
        assert!(
            (r / ratio - 1.0).abs() < 0.02,
            "d = {d} AU: ratio {r:.3}, expected {ratio}"
        );
    }
    // The implied speed, and the Rayleigh σ that has it as its mean.
    let v = implied_speed_kms(1000.0, 1.69);
    assert!((v - 50.6).abs() < 0.05, "implied v = {v}");
    assert!((Population::TABLE1_SPEED.speed_moment(1) / v - 1.0).abs() < 1e-3);
    for (d, published) in [(50.0, 0.00423), (500.0, 0.423), (5000.0, 42.3)] {
        let n = geometric_flybys_within(d, v);
        assert!((n / published - 1.0).abs() < 0.003, "d = {d}: {n}");
    }
}

/// Table 1, P(d) column: 0.42%, 34.5%, 81.6%, >99.9%. Our N gives
/// P(1000 AU) = 58.7% (ratio 0.72). The bookkeeping check — Eq. 9 on the
/// paper's own N column returns its P column to 0.1 percentage point — is
/// asserted separately so the two are not confused.
#[test]
fn table1_probability_within_1000_au() {
    let p = p_at_least_one(expected_flybys_within(1000.0, &Population::STATED));
    assert!((p - 0.587).abs() < 0.005, "P(<1 kAU) = {p}");
    for (n, p_pub) in [(0.00423, 0.0042), (0.423, 0.345), (1.69, 0.816)] {
        assert!((p_at_least_one(n) - p_pub).abs() < 1e-3, "bookkeeping {n}");
    }
    assert!(p_at_least_one(42.3) > 0.999);
}

// --------------------------------------------------------- Eqs. 7 and 10

/// Sect. 3.2: Γ ≈ 6.12e-13 yr⁻¹ for the Eq. 7 cross section at a = 500 AU,
/// P(ejection) ≈ 0.275% (Eq. 10). NOT reproduced: σv ∝ M⋆²/v, so Γ is
/// π(2G/((√2−1)v_orb))² n⋆ ⟨M⋆²⟩⟨1/v⟩; the published value needs
/// ⟨M⋆²⟩⟨1/v⟩ = 7.97e-3 (km/s)⁻¹. Ours: 1.81e-12 yr⁻¹ (ratio 2.95),
/// P = 0.81%. A single speed of 50.6 km/s (Table 1's) with the same
/// Salpeter 0.1–10 M☉ gives 5.97e-13 (0.98), which suggests the paper
/// evaluated Eqs. 1–10 at one representative speed; it does not say so.
/// Tolerance 1% (closed form).
#[test]
fn eq10_cross_section_rate() {
    let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU, &Population::STATED);
    assert!(
        (gamma / 6.12e-13 / 2.953 - 1.0).abs() < 0.01,
        "Γ = {gamma:e}"
    );
    let p = p_at_least_one(gamma * AGE_YR);
    assert!((p - 0.0081).abs() < 0.0002, "P = {p}");
    // Bookkeeping: Eq. 9 with the paper's own Γ returns its 0.275%.
    assert!((p_at_least_one(6.12e-13 * AGE_YR) - 0.00275).abs() < 1e-5);
}

// -------------------------------- Sect. 3.1 simulation, STATED population

/// Sect. 3.1: ejection rate 0.262% (2,756 of 1,050,040 flybys within
/// 1 kAU). NOT reproduced: ours 0.722% (7,582), ratio 2.75 (3σ counting
/// tolerance ±4.4%). Stars above 1 M☉ (4% of draws) cause most of those
/// ejections; Table 2's cross-section share and every bin of Fig. 3 are
/// 2.5–3× high too, so it is the population, not the dynamics. Before the
/// planets were made massive: 7,648 ejections.
#[test]
fn ejection_rate() {
    let (s, p) = (STATED, PUBLISHED);
    assert_miss("ejection rate", s.ejected, N_FULL, p.ejected, N_FULL, 2.751);
    let e = stated_ensemble();
    assert_matches_full(
        "ejection rate",
        e.ejection_rate(),
        s.ejected / N_FULL,
        e.n_runs,
    );
}

/// Sect. 3.1: clean ejection rate 0.176% (1,848). NOT reproduced: ours
/// 0.527% (5,538), ratio 3.00 (before: 5,562).
#[test]
fn clean_ejection_rate() {
    let (s, p) = (STATED, PUBLISHED);
    assert_miss("clean rate", s.clean, N_FULL, p.clean, N_FULL, 2.997);
    let e = stated_ensemble();
    assert_matches_full("clean rate", e.clean_rate(), s.clean / N_FULL, e.n_runs);
}

/// Abstract / Sect. 3.1: messy ejections are 32.9% of all ejections (908
/// of 2,756). NOT reproduced: ours 27.0% (2,044 of 7,582), ratio 0.82
/// (3σ ±3.1 points). Same order: a quarter to a third of ejections disturb
/// the known planets. Mutual planetary gravity changes 496 of 7,582
/// labels against Sun-only tracers, in both directions, so the share
/// barely moves (Sun-only: 2,034 messy).
#[test]
fn messy_share() {
    let (s, p) = (STATED, PUBLISHED);
    assert_miss("messy share", s.messy, s.ejected, p.messy, p.ejected, 0.818);
    assert!((STATED_MESSY_SUN_ONLY - s.messy).abs() < 15.0);
    assert!((STATED_LABEL_CHANGED / s.ejected - 0.065).abs() < 0.001);
    let e = stated_ensemble();
    assert_matches_full(
        "messy share",
        e.messy_fraction(),
        s.messy / s.ejected,
        e.n_ejected(),
    );
}

/// Sect. 3.1: "There were no messy ejections in which the Pluto–Neptune
/// resonance was broken without at least one body sustaining at least a
/// 0.05 change to its eccentricity." NOT reproduced: with Neptune and
/// Pluto integrated together, 655 of our 5,538 clean ejections (11.8%)
/// leave the 3:2 resonant argument circulating. A kick that changes
/// Pluto's e by ~0.01 changes its a by ~0.4 AU, more than the resonance
/// width, so circulation without |Δe| ≥ 0.05 is expected. These runs are
/// kept clean (as the paper's counts effectively do) and reported
/// separately.
#[test]
fn resonance_breaking_without_large_de() {
    let f = STATED_CLEAN_RESONANCE_BROKEN / STATED.clean;
    assert!((f - 0.118).abs() < 0.001, "{f}");
    let e = stated_ensemble();
    let x = e.n_clean_resonance_broken as f64 / e.n_clean as f64;
    assert_matches_full("resonance broken", x, f, e.n_clean);
}

/// Sect. 3.2: 98.5% of messy ejections passed closer to the Sun than to
/// Planet 9, and 91.5% never came within 200 AU of it. NOT reproduced:
/// ours 96.4% (3σ ±1.7 points) and 87.4% (±3.5 points), ratios 0.98 and
/// 0.95. The qualitative claim — messy ejections are solar-side
/// encounters — holds.
#[test]
fn messy_ejections_are_sunward() {
    let (s, p) = (STATED, PUBLISHED);
    assert_miss(
        "sunward",
        s.messy_sunward,
        s.messy,
        p.messy_sunward,
        p.messy,
        0.978,
    );
    let (k, kp) = (s.messy_beyond_200, p.messy_beyond_200);
    assert_miss("beyond 200 AU", k, s.messy, kp, p.messy, 0.954);
    let e = stated_ensemble();
    let n = e.n_messy;
    let closer = e.n_messy_closer_to_sun as f64 / n as f64;
    let beyond = e.n_messy_beyond_200 as f64 / n as f64;
    assert_matches_full("messy closer to Sun", closer, s.messy_sunward / s.messy, n);
    assert_matches_full(
        "messy beyond 200 AU",
        beyond,
        s.messy_beyond_200 / s.messy,
        n,
    );
}

/// Sect. 3.2: 31.9% of clean ejections were both sunward and beyond 200 AU
/// of Planet 9. NOT reproduced: ours 43.1% (2,387 of 5,538), ratio 1.35:
/// the heavy stars of the 0.1–10 M☉ IMF add distant Solar-type ejections.
#[test]
fn clean_ejections_sunward_and_far() {
    let (s, p) = (STATED, PUBLISHED);
    assert_miss(
        "clean both",
        s.clean_both,
        s.clean,
        p.clean_both,
        p.clean,
        1.352,
    );
    let e = stated_ensemble();
    let f = e.n_clean_sunward_and_beyond_200 as f64 / e.n_clean as f64;
    assert_matches_full("clean sunward & far", f, s.clean_both / s.clean, e.n_clean);
}

/// Table 2: 22.3% of non-messy flybys through the danger cross section
/// ended in a clean ejection (1,097 of 4,927), and those flybys are 0.47%
/// of all. NOT reproduced: ours 30.9% (4,529 of 14,635, ratio 1.39) and
/// 1.39% of all (ratio 2.97). The share through the cross section depends
/// only on the sampled masses, speeds and geometry, not on the dynamics,
/// so this is direct evidence that the stated population is not the one
/// simulated. The paper also does not say which speeds Eq. 6 takes.
#[test]
fn table2_cross_section() {
    let (s, p) = (STATED, PUBLISHED);
    assert_miss("cross success", s.p9, s.cross(), p.p9, p.cross(), 1.391);
    assert_miss("cross share", s.cross(), N_FULL, p.cross(), N_FULL, 2.971);
    let e = stated_ensemble();
    assert_matches_full(
        "cross-section success",
        e.cross_section_success(),
        s.p9 / s.cross(),
        e.n_p9 + e.n_cross_no_impact,
    );
    assert_matches_full(
        "cross-section share",
        e.clean_cross_fraction(),
        s.cross() / N_FULL,
        e.n_runs,
    );
}

/// Table 3: clean ejections split P9 59.4%, Solar 32.3%, Hybrid 8.4%.
/// NOT reproduced: ours 81.8 / 17.3 / 1.0% (ratios 1.38, 0.54, 0.11),
/// same ordering. The split also hangs on which speeds enter Eq. 6: the
/// paper's Hybrid class sits within ~350 AU of Planet 9 (Fig. 5), close
/// passages that its cross section excluded and ours includes.
#[test]
fn table3_clean_subtypes() {
    let (s, p) = (STATED, PUBLISHED);
    assert_miss("P9", s.p9, s.clean, p.p9, p.clean, 1.377);
    assert_miss("Solar", s.solar, s.clean, p.solar, p.clean, 0.534);
    assert_miss("Hybrid", s.hybrid, s.clean, p.hybrid, p.clean, 0.114);
    let e = stated_ensemble();
    let (p9, solar, hybrid) = e.subtype_fractions();
    assert!(p9 > solar && solar >= hybrid, "published ordering");
    let n = e.n_clean;
    assert_matches_full("P9 subtype", p9, s.p9 / s.clean, n);
    assert_matches_full("Solar subtype", solar, s.solar / s.clean, n);
    assert_matches_full("Hybrid subtype", hybrid, s.hybrid / s.clean, n);
}

/// Eq. 4 and abstract: P(clean ejection over 4.5 Gyr) = 1.69 × 0.176% =
/// 0.297%, and 0.444% for any ejection. NOT reproduced: with the paper's
/// N(<1 kAU) = 1.69 and our rates, 0.891% and 1.220% (ratios 3.00, 2.75);
/// with our own N = 0.88 as well, 0.466% and 0.638% (the Table 1 and rate
/// misses partly cancel). The conclusion — Planet 9 is very unlikely to
/// have been ejected by a post-cluster flyby — still holds.
#[test]
fn eq4_lifetime_ejection_probability() {
    let clean = 1.69 * STATED.clean / N_FULL;
    let any = 1.69 * STATED.ejected / N_FULL;
    assert!((clean - 0.00891).abs() < 2e-5, "clean {clean}");
    assert!((any - 0.01220).abs() < 2e-5, "any {any}");
    let n1000 = expected_flybys_within(B_MAX_AU, &Population::STATED);
    assert!((n1000 * STATED.clean / N_FULL - 0.00466).abs() < 2e-5);
    assert!((n1000 * STATED.ejected / N_FULL - 0.00638).abs() < 2e-5);
}

// ------------------------- INFERRED population: Salpeter cut at 1 M☉
//
// Not stated by the paper; chosen after seeing the statistics above. These
// tests record what the paper's numbers would look like IF its IMF were
// cut at ~1 M☉ (everything else as stated).

/// Would reproduce if the IMF were cut at ~1 M☉: rates come down from
/// 2.75× / 3.00× to 1.21× / 1.17× (still outside the 3σ tolerances of
/// ±7.7% / ±9.5%). With a 0.08 M☉ floor instead of 0.1 the same model
/// gives 0.8× (60,000-flyby run, `main 60000 21 2 0.08 1`); the published
/// rate lies between the two usual floors, which we do not tune between.
#[test]
fn inferred_capped_1msun_rates() {
    let (c, p) = (CAPPED, PUBLISHED);
    assert_miss(
        "capped ejection rate",
        c.ejected,
        N_FULL,
        p.ejected,
        N_FULL,
        1.206,
    );
    assert_miss("capped clean rate", c.clean, N_FULL, p.clean, N_FULL, 1.174);
}

/// Would reproduce if the IMF were cut at ~1 M☉: the published ratios that
/// do not depend on the overall normalisation — messy share 32.9% (ours
/// 34.7%), messy sunward 98.5% (98.3%), clean sunward-and-far 31.9%
/// (32.2%), Table 2 success 22.3% (22.9%) — are all within 3σ. Still
/// missing: messy beyond 200 AU 91.5% (86.3%), the Table 2 cross-section
/// share 0.47% (0.69%), Table 3 (76.3 / 21.1 / 2.6%), and the resonance
/// result (223 of 2,170 clean ejections, 10.3%, break it; paper 0).
#[test]
fn inferred_capped_1msun_ratios() {
    let (c, p) = (CAPPED, PUBLISHED);
    assert!(reproduces(c.messy, c.ejected, p.messy, p.ejected));
    assert!(reproduces(
        c.messy_sunward,
        c.messy,
        p.messy_sunward,
        p.messy
    ));
    assert!(reproduces(c.clean_both, c.clean, p.clean_both, p.clean));
    assert!(reproduces(c.p9, c.cross(), p.p9, p.cross()));
    assert!(!reproduces(
        c.messy_beyond_200,
        c.messy,
        p.messy_beyond_200,
        p.messy
    ));
    assert!(!reproduces(c.cross(), N_FULL, p.cross(), N_FULL));
    for (k, kp) in [(c.p9, p.p9), (c.solar, p.solar), (c.hybrid, p.hybrid)] {
        assert!(!reproduces(k, c.clean, kp, p.clean));
    }
    assert!((CAPPED_CLEAN_RESONANCE_BROKEN / c.clean - 0.103).abs() < 0.001);
    assert!((CAPPED_MESSY_SUN_ONLY - c.messy).abs() < 10.0);
    assert!((CAPPED_LABEL_CHANGED / c.ejected - 0.057).abs() < 0.001);
    // Closed form: Table 1 is unchanged (same speeds), Γ drops to 0.56×.
    let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU, &Population::CAPPED_1MSUN);
    assert!(
        (gamma / 6.12e-13 / 0.564 - 1.0).abs() < 0.01,
        "Γ = {gamma:e}"
    );
}

/// The inferred population's default 20,000-flyby sample agrees with its
/// paper-scale counts.
#[test]
fn inferred_capped_1msun_default_sample() {
    assert_sample_matches(capped_ensemble(), &CAPPED);
}

/// The stated population's default sample, checked on every class at once
/// (the per-number tests above check them one by one).
#[test]
fn stated_default_sample() {
    assert_sample_matches(stated_ensemble(), &STATED);
}

// ------------------------------------------------------- paper scale

/// Print and check a paper-scale ensemble against recorded counts, to ±3
/// counts: separately compiled binaries have flipped one or two borderline
/// runs at the last-bit level.
fn check_paper_scale(pop: &Population, c: &Counts, extra: [f64; 3]) -> EnsembleSummary {
    let s = run_ensemble(PAPER_N_RUNS, SEED, pop);
    println!(
        "ejected {} clean {} messy {} P9 {} Solar {} Hybrid {} cross-no-impact {} \
         messy-sunward {} messy-beyond-200 {} clean-both {} clean-resonance-broken {} \
         Sun-only-messy {} label-changed {}",
        s.n_ejected(),
        s.n_clean,
        s.n_messy,
        s.n_p9,
        s.n_solar,
        s.n_hybrid,
        s.n_cross_no_impact,
        s.n_messy_closer_to_sun,
        s.n_messy_beyond_200,
        s.n_clean_sunward_and_beyond_200,
        s.n_clean_resonance_broken,
        s.n_messy_sun_only,
        s.n_label_changed
    );
    println!("Fig. 3 (100 AU bins): {:?}", s.fig3_curve(20));
    let counts = [
        (s.n_ejected(), c.ejected),
        (s.n_clean, c.clean),
        (s.n_messy, c.messy),
        (s.n_p9, c.p9),
        (s.n_solar, c.solar),
        (s.n_hybrid, c.hybrid),
        (s.n_cross_no_impact, c.cross_no_impact),
        (s.n_messy_closer_to_sun, c.messy_sunward),
        (s.n_messy_beyond_200, c.messy_beyond_200),
        (s.n_clean_sunward_and_beyond_200, c.clean_both),
        (s.n_clean_resonance_broken, extra[0]),
        (s.n_messy_sun_only, extra[1]),
        (s.n_label_changed, extra[2]),
    ];
    for (k, (got, want)) in counts.iter().enumerate() {
        assert!(
            (*got as f64 - want).abs() <= 3.0,
            "count {k}: {got} vs {want}"
        );
    }
    s
}

/// Paper scale, [`Population::STATED`]: 1,050,040 flybys (about an hour
/// at 3–4 threads); the STATED counts above. Fig. 3 is 2.5–3.4× the
/// published curve (read off the figure: ~1.7% at 100–200 AU, ~0.4% at
/// 400–500 AU, ~0.12% at 900–1000 AU).
#[test]
#[ignore]
fn paper_scale_stated_population() {
    let extra = [
        STATED_CLEAN_RESONANCE_BROKEN,
        STATED_MESSY_SUN_ONLY,
        STATED_LABEL_CHANGED,
    ];
    let s = check_paper_scale(&Population::STATED, &STATED, extra);
    let curve = s.fig3_curve(20);
    for (bin, published) in [(1, 1.7), (4, 0.4), (9, 0.12)] {
        let r = curve[bin].1 / published;
        assert!(r > 2.0 && r < 4.0, "Fig. 3 bin {bin}: ratio {r}");
    }
}

/// Paper scale, INFERRED [`Population::CAPPED_1MSUN`] (27 min at 3
/// threads); the CAPPED counts above. Its Fig. 3 is within 0.67–1.5× of
/// the published curve at the three read-off points.
#[test]
#[ignore]
fn paper_scale_capped_1msun() {
    let extra = [
        CAPPED_CLEAN_RESONANCE_BROKEN,
        CAPPED_MESSY_SUN_ONLY,
        CAPPED_LABEL_CHANGED,
    ];
    let s = check_paper_scale(&Population::CAPPED_1MSUN, &CAPPED, extra);
    let curve = s.fig3_curve(20);
    for (bin, published) in [(1, 1.7), (4, 0.4), (9, 0.12)] {
        let r = curve[bin].1 / published;
        assert!(r > 0.67 && r < 1.5, "Fig. 3 bin {bin}: ratio {r}");
    }
}
