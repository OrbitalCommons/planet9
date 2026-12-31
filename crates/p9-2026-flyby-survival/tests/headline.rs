//! Headline numbers of Dahlen, Edelman & Martin (2026), arXiv:2611.41595.
//!
//! Every simulated number comes from our flyby ensemble (see the crate
//! docs): Planet 9 a tracer through the exact Sun–star hyperbola, the known
//! planets integrated with their mutual gravity whenever Planet 9 is
//! ejected.
//!
//! The headline is [`Setup::AUTHOR_CODE`]: the sampling choices READ from
//! the first author's public repository (Salpeter 0.1–3 M☉, Rayleigh
//! σ = 21 km/s truncated to 10–140 km/s, the aiming cone, the Planet 9
//! draw), with the paper's stated 60,000 yr schedule and |Δe| ≥ 0.05
//! criterion where the repository differs. It is the headline because of
//! its provenance, not its agreement: it is the only documented source of
//! what the paper leaves unstated. Each test asserts what it gives, and
//! whether that reproduces the published number.
//!
//! Three labelled alternatives follow:
//! - the repository's own criterion and launcher schedule
//!   ([`Setup::AUTHOR_CODE_SNAPSHOT`]), compared with the counts in the
//!   repository's notebook as well as with the paper;
//! - [`Population::STATED`], our ASSUMPTION before the repository was
//!   found (Salpeter 0.1–10 M☉, our reading of the text; the former
//!   headline, values unchanged);
//! - [`Population::CAPPED_1MSUN`], an INFERRED population (Salpeter cut at
//!   1 M☉) chosen after seeing the statistics.
//!
//! Each published number is compared with OUR FULL-SCALE value (1,050,040
//! flybys, seed 20261130, the `#[ignore]`d tests at the bottom) with a 3σ
//! tolerance that combines the binomial (counting) errors of the paper's
//! sample and ours. Separately, default-size samples (20,000–40,000
//! flybys, about two minutes in all) are checked against our full-scale
//! values within their own 3σ, so the default suite computes the same
//! numbers at reduced scale.

use std::sync::OnceLock;

use p9_2026_flyby_survival::analytic::{
    cross_section_rate_per_yr, expected_flybys_within, geometric_flybys_within, implied_speed_kms,
    p_at_least_one,
};
use p9_2026_flyby_survival::sampling::Population;
use p9_2026_flyby_survival::simulation::{
    run_ensemble, run_ensemble_with, EnsembleSummary, MessyCriterion, Setup,
};
use p9_2026_flyby_survival::{
    AGE_YR, ANALYTIC_A_AU, B_MAX_AU, PAPER_N_RUNS, RAYLEIGH_SIGMA_KMS, SNAPSHOT_N_RUNS,
};

const SEED: u64 = 20_261_130;
const N_DEFAULT: usize = 20_000;
/// Default sample of the author-code setups: their ejection rates are a
/// third of the assumed population's, so the sample is twice as large.
const N_DEFAULT_AUTHOR: usize = 40_000;
const N_FULL: f64 = PAPER_N_RUNS as f64;
const N_NOTEBOOK: f64 = SNAPSHOT_N_RUNS as f64;

/// Counts out of `runs` flybys.
struct Counts {
    runs: f64,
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
    /// Clean ejections with the Pluto–Neptune resonance broken.
    clean_resonance_broken: f64,
    /// Ejections the Sun-only planet tracers would call messy.
    messy_sun_only: f64,
    /// Ejections whose label differs between the two planet models.
    label_changed: f64,
}

impl Counts {
    fn cross(&self) -> f64 {
        self.p9 + self.cross_no_impact
    }
}

/// Published (Sect. 3.1–3.2, Tables 2 and 3). The Sect. 3.2 percentages
/// (98.5%, 91.5%, 31.9%) are turned into counts of the messy / clean
/// totals. The paper reports no clean-but-resonance-broken case; it has no
/// Sun-only model.
const PUBLISHED: Counts = Counts {
    runs: N_FULL,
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
    clean_resonance_broken: 0.0,
    messy_sun_only: f64::NAN,
    label_changed: f64::NAN,
};

/// Ours, HEADLINE [`Setup::AUTHOR_CODE`] (`paper_scale_author_code`).
const AUTHOR: Counts = Counts {
    runs: N_FULL,
    ejected: 2680.0,
    clean: 1770.0,
    messy: 910.0,
    p9: 1243.0,
    solar: 489.0,
    hybrid: 38.0,
    cross_no_impact: 3017.0,
    messy_sunward: 894.0,
    messy_beyond_200: 841.0,
    clean_both: 522.0,
    clean_resonance_broken: 281.0,
    messy_sun_only: 870.0,
    label_changed: 214.0,
};

/// The same ensemble with the repository's 10% relative criterion
/// ([`MessyCriterion::RelativeDe`]) in place of the paper's 0.05.
const AUTHOR_RELATIVE: Counts = Counts {
    runs: N_FULL,
    ejected: 2680.0,
    clean: 1113.0,
    messy: 1567.0,
    p9: 981.0,
    solar: 106.0,
    hybrid: 26.0,
    cross_no_impact: 3017.0,
    messy_sunward: 1314.0,
    messy_beyond_200: 1272.0,
    clean_both: 126.0,
    clean_resonance_broken: 8.0,
    messy_sun_only: 870.0,
    label_changed: 697.0,
};

/// Ours, [`Setup::AUTHOR_CODE_SNAPSHOT`]: the repository as it stands
/// (15,000 yr runs, 10% criterion, its resonance test), over the 1,024,985
/// runs its notebook tallies (`notebook_scale_author_code_snapshot`).
const SNAPSHOT: Counts = Counts {
    runs: N_NOTEBOOK,
    ejected: 2204.0,
    clean: 889.0,
    messy: 1315.0,
    p9: 831.0,
    solar: 35.0,
    hybrid: 23.0,
    cross_no_impact: 3261.0,
    messy_sunward: 1196.0,
    messy_beyond_200: 1149.0,
    clean_both: 57.0,
    clean_resonance_broken: 84.0,
    messy_sun_only: 813.0,
    label_changed: 502.0,
};

/// The same ensemble with the paper's 0.05 criterion: the launcher's
/// 15,000 yr schedule on its own.
const SNAPSHOT_ABSOLUTE: Counts = Counts {
    runs: N_NOTEBOOK,
    ejected: 2204.0,
    clean: 1354.0,
    messy: 850.0,
    p9: 994.0,
    solar: 335.0,
    hybrid: 25.0,
    cross_no_impact: 3261.0,
    messy_sunward: 846.0,
    messy_beyond_200: 803.0,
    clean_both: 391.0,
    clean_resonance_broken: 487.0,
    messy_sun_only: 813.0,
    label_changed: 91.0,
};

/// The repository's notebook (`dataParser.ipynb`, cell 10 output):
/// clean ejections, off resonance, known planets perturbed or ejected, no
/// effect; 1,024,985 runs.
const NOTEBOOK_CLASSES: [f64; 4] = [850.0, 25_669.0, 40_428.0, 958_038.0];
/// Ours, the same four classes from 50,000 runs of the snapshot setup with
/// the known planets integrated in every run (`snapshot_four_classes`).
const SNAPSHOT_CLASSES_N: usize = 50_000;
const SNAPSHOT_CLASSES: [f64; 4] = [37.0, 1801.0, 2083.0, 46_079.0];

/// Ours, ASSUMED [`Population::STATED`] (`paper_scale_stated_population`).
const STATED: Counts = Counts {
    runs: N_FULL,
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
    clean_resonance_broken: 655.0,
    messy_sun_only: 2034.0,
    label_changed: 496.0,
};

/// Ours, INFERRED [`Population::CAPPED_1MSUN`] (`paper_scale_capped_1msun`).
const CAPPED: Counts = Counts {
    runs: N_FULL,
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
    clean_resonance_broken: 223.0,
    messy_sun_only: 1151.0,
    label_changed: 190.0,
};

fn author_ensemble() -> &'static EnsembleSummary {
    static E: OnceLock<EnsembleSummary> = OnceLock::new();
    E.get_or_init(|| run_ensemble_with(N_DEFAULT_AUTHOR, SEED, &Setup::AUTHOR_CODE))
}

fn snapshot_ensemble() -> &'static EnsembleSummary {
    static E: OnceLock<EnsembleSummary> = OnceLock::new();
    E.get_or_init(|| run_ensemble_with(N_DEFAULT_AUTHOR, SEED, &Setup::AUTHOR_CODE_SNAPSHOT))
}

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

/// Difference of the fractions `k1/n1` and `k2/n2` in units of their
/// combined binomial 1σ.
fn sigmas(k1: f64, n1: f64, k2: f64, n2: f64) -> f64 {
    (k1 / n1 - k2 / n2) / (sigma(k1 / n1, n1).powi(2) + sigma(k2 / n2, n2).powi(2)).sqrt()
}

/// Whether our full-scale fraction `k/n` reproduces the published `kp/np`:
/// within the 3σ counting tolerance of the two samples.
fn reproduces(k: f64, n: f64, kp: f64, np: f64) -> bool {
    sigmas(k, n, kp, np).abs() < 3.0
}

/// Our full-scale fraction `k/n` over the published `kp/np` is `ratio`
/// (to 0.005), and it is inside the 3σ counting tolerance: reproduced.
fn assert_reproduces(name: &str, k: f64, n: f64, kp: f64, np: f64, ratio: f64) {
    let r = (k / n) / (kp / np);
    assert!(
        (r - ratio).abs() < 0.005,
        "{name}: ratio {r:.4}, recorded {ratio}"
    );
    let s = sigmas(k, n, kp, np);
    assert!(s.abs() < 3.0, "{name}: {s:.2}σ, no longer reproduces");
}

/// Our full-scale fraction `k/n` over the published `kp/np` is `ratio`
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
/// full-scale value `full` within 3σ.
fn assert_matches_full(name: &str, x: f64, full: f64, n: usize) {
    let tol = 3.0 * sigma(full, n as f64);
    assert!(
        (x - full).abs() < tol,
        "{name}: {x:.5} vs full-scale {full:.5} (±{tol:.5}, n = {n})"
    );
}

/// Check a default-size sample against full-scale counts `c`.
fn assert_sample_matches(s: &EnsembleSummary, c: &Counts) {
    assert_matches_full(
        "ejection rate",
        s.ejection_rate(),
        c.ejected / c.runs,
        s.n_runs,
    );
    assert_matches_full("clean rate", s.clean_rate(), c.clean / c.runs, s.n_runs);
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
    let broken = s.n_clean_resonance_broken as f64 / s.n_clean as f64;
    assert_matches_full(
        "clean resonance broken",
        broken,
        c.clean_resonance_broken / c.clean,
        s.n_clean,
    );
    assert_matches_full(
        "cross-section success",
        s.cross_section_success(),
        c.p9 / c.cross(),
        s.n_p9 + s.n_cross_no_impact,
    );
    assert_matches_full(
        "cross-section share",
        s.clean_cross_fraction(),
        c.cross() / c.runs,
        s.n_runs,
    );
    let (p9, solar, hybrid) = s.subtype_fractions();
    assert_matches_full("P9 subtype", p9, c.p9 / c.clean, s.n_clean);
    assert_matches_full("Solar subtype", solar, c.solar / c.clean, s.n_clean);
    assert_matches_full("Hybrid subtype", hybrid, c.hybrid / c.clean, s.n_clean);
}

// =================== HEADLINE: sampling read from the author's repository

// ---------------------------------------------------------------- Table 1

/// Table 1: expected flybys within d = 50, 500, 1000, 5000 AU over 4.5 Gyr
/// (published 0.00423, 0.423, 1.69, 42.3). NOT reproduced: N = n⋆⟨σv⟩t
/// over the repository's speeds (Rayleigh σ = 21 km/s on 10–140 km/s,
/// ⟨v⟩ = 28.7 km/s) and masses is 0.57–0.60 × published at every d
/// (0.52–0.57 for the untruncated Rayleigh). The published column scales
/// exactly as d² (no focusing) and implies a single speed of 50.6 km/s; no
/// standard reading of σ = 21 km/s gives that (Maxwellian ⟨v⟩ 33.5,
/// flux-weighted Maxwellian 39.5, three Rayleigh components 49.4 km/s),
/// and Table 1 is not computed anywhere in the repository. Tolerance 2% on
/// the ratio (closed form).
#[test]
fn table1_expected_flybys() {
    for (d, published, ratio) in [
        (50.0, 0.00423, 0.604),
        (500.0, 0.423, 0.570),
        (1000.0, 1.69, 0.569),
        (5000.0, 42.3, 0.567),
    ] {
        let r = expected_flybys_within(d, &Population::AUTHOR_CODE) / published;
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

/// Table 1, P(d) column: 0.42%, 34.5%, 81.6%, >99.9%. Our N(<1 kAU) = 0.96
/// gives P = 61.8% (ratio 0.76). The bookkeeping check — Eq. 9 on the
/// paper's own N column returns its P column to 0.1 percentage point — is
/// asserted separately so the two are not confused.
#[test]
fn table1_probability_within_1000_au() {
    let n = expected_flybys_within(1000.0, &Population::AUTHOR_CODE);
    assert!((n - 0.961).abs() < 0.005, "N(<1 kAU) = {n}");
    let p = p_at_least_one(n);
    assert!((p - 0.618).abs() < 0.005, "P(<1 kAU) = {p}");
    for (n, p_pub) in [(0.00423, 0.0042), (0.423, 0.345), (1.69, 0.816)] {
        assert!((p_at_least_one(n) - p_pub).abs() < 1e-3, "bookkeeping {n}");
    }
    assert!(p_at_least_one(42.3) > 0.999);
}

// --------------------------------------------------------- Eqs. 7 and 10

/// Sect. 3.2: Γ ≈ 6.12e-13 yr⁻¹ for the Eq. 7 cross section at a = 500 AU,
/// P(ejection) ≈ 0.275% (Eq. 10). NOT reproduced, by 9%: σv ∝ M⋆²/v, so Γ
/// is π(2G/((√2−1)v_orb))² n⋆ ⟨M⋆²⟩⟨1/v⟩; over the repository's population
/// that is 5.54e-13 yr⁻¹ (ratio 0.906), P = 0.249%. (The assumed 0.1–10 M☉
/// population gave 2.95×.) Tolerance 1% (closed form).
///
/// INFERRED, not stated: the published Γ is within 2% of Eq. 7 evaluated
/// at the single speed v∞ = σ = 21 km/s with the 0.1–3 M☉ ⟨M⋆²⟩ (6.23e-13,
/// ratio 1.018). The paper does not say which speed enters Eq. 7, and the
/// repository does not compute Γ.
#[test]
fn eq10_cross_section_rate() {
    let pop = Population::AUTHOR_CODE;
    let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU, &pop);
    assert!(
        (gamma / 6.12e-13 / 0.906 - 1.0).abs() < 0.01,
        "Γ = {gamma:e}"
    );
    let p = p_at_least_one(gamma * AGE_YR);
    assert!((p - 0.00249).abs() < 0.00002, "P = {p}");
    // Bookkeeping: Eq. 9 with the paper's own Γ returns its 0.275%.
    assert!((p_at_least_one(6.12e-13 * AGE_YR) - 0.00275).abs() < 1e-5);
    // Γ ∝ ⟨1/v⟩, so the single-speed value is Γ / (⟨1/v⟩ · 21 km/s).
    let single = gamma / (pop.speed_moment(-1) * RAYLEIGH_SIGMA_KMS);
    assert!(
        (single / 6.12e-13 - 1.018).abs() < 0.005,
        "single-speed Γ = {single:e}"
    );
}

// --------------------------------------------- Sect. 3.1–3.3 simulation

/// Sect. 3.1: ejection rate 0.262% (2,756 of 1,050,040 flybys within
/// 1 kAU). REPRODUCED: ours 0.255% (2,680), ratio 0.972, 1.0σ of the two
/// samples' counting errors (3σ tolerance ±8.0%). The assumed 0.1–10 M☉
/// population gave 0.722% (ratio 2.75).
#[test]
fn ejection_rate() {
    let (a, p) = (AUTHOR, PUBLISHED);
    assert_reproduces("ejection rate", a.ejected, a.runs, p.ejected, p.runs, 0.972);
    let e = author_ensemble();
    assert_matches_full(
        "ejection rate",
        e.ejection_rate(),
        a.ejected / a.runs,
        e.n_runs,
    );
}

/// Sect. 3.1: clean ejection rate 0.176% (1,848). REPRODUCED: ours 0.169%
/// (1,770), ratio 0.958, 1.3σ (3σ tolerance ±9.8%). Assumed population:
/// 0.527% (ratio 3.00).
#[test]
fn clean_ejection_rate() {
    let (a, p) = (AUTHOR, PUBLISHED);
    assert_reproduces("clean rate", a.clean, a.runs, p.clean, p.runs, 0.958);
    let e = author_ensemble();
    assert_matches_full("clean rate", e.clean_rate(), a.clean / a.runs, e.n_runs);
}

/// Abstract / Sect. 3.1: messy ejections are 32.9% of all ejections (908
/// of 2,756). REPRODUCED: ours 34.0% (910 of 2,680), ratio 1.031, 0.8σ
/// (3σ tolerance ±3.8 points). Mutual planetary gravity changes 214 of
/// the 2,680 labels against Sun-only tracers (which give 870 messy).
#[test]
fn messy_share() {
    let (a, p) = (AUTHOR, PUBLISHED);
    assert_reproduces("messy share", a.messy, a.ejected, p.messy, p.ejected, 1.031);
    assert!((a.messy_sun_only - a.messy).abs() < 45.0);
    assert!((a.label_changed / a.ejected - 0.080).abs() < 0.001);
    let e = author_ensemble();
    assert_matches_full(
        "messy share",
        e.messy_fraction(),
        a.messy / a.ejected,
        e.n_ejected(),
    );
}

/// Sect. 3.1: "There were no messy ejections in which the Pluto–Neptune
/// resonance was broken without at least one body sustaining at least a
/// 0.05 change to its eccentricity." NOT reproduced: with Neptune and
/// Pluto integrated together, 281 of our 1,770 clean ejections (15.9%)
/// leave the 3:2 resonant argument circulating (it comes within 10° of 0°
/// in the last 20 kyr). A kick that changes Pluto's e by ~0.01 changes its
/// a by ~0.4 AU, more than the resonance width, so circulation without
/// |Δe| ≥ 0.05 is expected. These runs are kept clean (as the paper's
/// counts effectively do) and reported separately. The repository's own
/// resonance test is a different, much stricter one (see
/// `snapshot_reproduces_the_notebook`), and how the paper decided
/// "librates or circulates" is not in the repository.
#[test]
fn resonance_breaking_without_large_de() {
    let f = AUTHOR.clean_resonance_broken / AUTHOR.clean;
    assert!((f - 0.159).abs() < 0.001, "{f}");
    let e = author_ensemble();
    let x = e.n_clean_resonance_broken as f64 / e.n_clean as f64;
    assert_matches_full("resonance broken", x, f, e.n_clean);
}

/// Sect. 3.2: 98.5% of messy ejections passed closer to the Sun than to
/// Planet 9, and 91.5% never came within 200 AU of it. REPRODUCED: ours
/// 98.2% (0.4σ) and 92.4% (0.7σ).
#[test]
fn messy_ejections_are_sunward() {
    let (a, p) = (AUTHOR, PUBLISHED);
    assert_reproduces(
        "sunward",
        a.messy_sunward,
        a.messy,
        p.messy_sunward,
        p.messy,
        0.997,
    );
    let (k, kp) = (a.messy_beyond_200, p.messy_beyond_200);
    assert_reproduces("beyond 200 AU", k, a.messy, kp, p.messy, 1.010);
    let e = author_ensemble();
    let n = e.n_messy;
    let closer = e.n_messy_closer_to_sun as f64 / n as f64;
    let beyond = e.n_messy_beyond_200 as f64 / n as f64;
    assert_matches_full("messy closer to Sun", closer, a.messy_sunward / a.messy, n);
    assert_matches_full(
        "messy beyond 200 AU",
        beyond,
        a.messy_beyond_200 / a.messy,
        n,
    );
}

/// Sect. 3.2: 31.9% of clean ejections were both sunward and beyond 200 AU
/// of Planet 9. REPRODUCED: ours 29.5% (522 of 1,770), ratio 0.924, 1.6σ.
#[test]
fn clean_ejections_sunward_and_far() {
    let (a, p) = (AUTHOR, PUBLISHED);
    assert_reproduces(
        "clean both",
        a.clean_both,
        a.clean,
        p.clean_both,
        p.clean,
        0.924,
    );
    let e = author_ensemble();
    let f = e.n_clean_sunward_and_beyond_200 as f64 / e.n_clean as f64;
    assert_matches_full("clean sunward & far", f, a.clean_both / a.clean, e.n_clean);
}

/// Table 2: 22.3% of non-messy flybys through the danger cross section
/// ended in a clean ejection (1,097 of 4,927), and those flybys are 0.47%
/// of all. NOT reproduced: ours 29.2% (1,243 of 4,260, ratio 1.31, 7.6σ)
/// and 0.41% of all (ratio 0.865, 7.0σ): fewer flybys pass through our
/// cross section, and more of them eject. The Eq. 6 test is not in the
/// repository at all, so which v_orb, which v∞ and which closest approach
/// the paper used are unknown (the repository samples distances once per
/// output: every 1.5 yr with the launcher's arguments, 6 yr if 10,000
/// outputs were kept over 60,000 yr, in which a 26 km/s star moves 8 or
/// 33 AU); ours are v_orb = √(GM☉/a₉), v∞ = the sampled speed, and the
/// true minimum.
#[test]
fn table2_cross_section() {
    let (a, p) = (AUTHOR, PUBLISHED);
    assert_miss("cross success", a.p9, a.cross(), p.p9, p.cross(), 1.311);
    assert_miss("cross share", a.cross(), a.runs, p.cross(), p.runs, 0.865);
    let e = author_ensemble();
    assert_matches_full(
        "cross-section success",
        e.cross_section_success(),
        a.p9 / a.cross(),
        e.n_p9 + e.n_cross_no_impact,
    );
    assert_matches_full(
        "cross-section share",
        e.clean_cross_fraction(),
        a.cross() / a.runs,
        e.n_runs,
    );
}

/// Table 3: clean ejections split P9 59.4%, Solar 32.3%, Hybrid 8.4%.
/// NOT reproduced: ours 70.2 / 27.6 / 2.1% (ratios 1.18, 0.86, 0.26; 6.9σ,
/// 3.0σ, 8.5σ), same ordering. The split inherits Table 2's unknowns (the
/// Eq. 6 test) and adds another: the Sun's final velocity is neither
/// stored nor computed in the repository, which recentres on the centre of
/// mass at every output.
#[test]
fn table3_clean_subtypes() {
    let (a, p) = (AUTHOR, PUBLISHED);
    assert_miss("P9", a.p9, a.clean, p.p9, p.clean, 1.183);
    assert_miss("Hybrid", a.hybrid, a.clean, p.hybrid, p.clean, 0.256);
    // Solar sits on the edge of the tolerance: recorded, not classed.
    let solar = sigmas(a.solar, a.clean, p.solar, p.clean);
    assert!((solar + 3.04).abs() < 0.2, "Solar {solar:.2}σ");
    let ratio = (a.solar / a.clean) / (p.solar / p.clean);
    assert!((ratio - 0.857).abs() < 0.005, "Solar ratio {ratio}");
    let e = author_ensemble();
    let (p9, solar, hybrid) = e.subtype_fractions();
    assert!(p9 > solar && solar >= hybrid, "published ordering");
    let n = e.n_clean;
    assert_matches_full("P9 subtype", p9, a.p9 / a.clean, n);
    assert_matches_full("Solar subtype", solar, a.solar / a.clean, n);
    assert_matches_full("Hybrid subtype", hybrid, a.hybrid / a.clean, n);
}

/// Eq. 4 and abstract: P(clean ejection over 4.5 Gyr) = 1.69 × 0.176% =
/// 0.297%, and 0.444% for any ejection. With the paper's N(<1 kAU) = 1.69
/// and our rates: 0.285% and 0.431% (ratios 0.958 and 0.972, reproduced as
/// the rates are). With our own N = 0.96 as well: 0.162% and 0.245%
/// (0.55×), because Table 1 is not reproduced. The conclusion — Planet 9
/// is very unlikely to have been ejected by a post-cluster flyby — holds
/// either way.
#[test]
fn eq4_lifetime_ejection_probability() {
    let clean = 1.69 * AUTHOR.clean / AUTHOR.runs;
    let any = 1.69 * AUTHOR.ejected / AUTHOR.runs;
    assert!((clean - 0.00285).abs() < 2e-5, "clean {clean}");
    assert!((any - 0.00431).abs() < 2e-5, "any {any}");
    let n1000 = expected_flybys_within(B_MAX_AU, &Population::AUTHOR_CODE);
    assert!((n1000 * AUTHOR.clean / AUTHOR.runs - 0.00162).abs() < 2e-5);
    assert!((n1000 * AUTHOR.ejected / AUTHOR.runs - 0.00245).abs() < 2e-5);
}

/// The headline setup's default sample, checked on every class at once
/// (the per-number tests above check them one by one).
#[test]
fn author_code_default_sample() {
    assert_sample_matches(author_ensemble(), &AUTHOR);
}

// ============ ALTERNATIVE: the repository's own criterion and schedule
//
// Where the repository and the paper's text disagree, the headline takes
// the paper's value. These tests record what the repository's values give.

/// The repository's criterion (a known planet's eccentricity more than 10%
/// from the unperturbed run's, `p9Functions.py` line 430) on the paper's
/// schedule: 1,567 of the 2,680 ejections are messy (58.5%; published
/// 32.9%) and 1,113 clean (0.60× the published 1,848). So the paper's
/// numbers were not made with the 10% criterion: its text (0.05) and its
/// counts agree with each other and not with the repository.
#[test]
fn repository_criterion_on_the_paper_schedule() {
    let (r, p) = (AUTHOR_RELATIVE, PUBLISHED);
    assert_miss("clean rate", r.clean, r.runs, p.clean, p.runs, 0.602);
    assert_miss("messy share", r.messy, r.ejected, p.messy, p.ejected, 1.775);
    let e = author_ensemble().reclassified(MessyCriterion::RelativeDe);
    assert_sample_matches(&e, &r);
}

/// Does our implementation of the repository snapshot reproduce the
/// repository's own notebook? YES for the one count that can be compared
/// at full scale: the notebook shows 850 clean ejections in 1,024,985
/// runs; the snapshot as it stands (15,000 yr runs with the star at
/// 3,750 yr, the 10% criterion, and its resonance test, which here
/// removes 84 of 889) gives 805, ratio 0.947, 1.1σ.
///
/// Does the snapshot reproduce the paper? NO: 805 in 1,024,985 is 0.45×
/// the paper's clean rate (1,848 in 1,050,040), and its 2,204 ejections
/// are 0.82× the paper's rate. The snapshot is not what produced the
/// paper; the paper's own stated schedule and criterion, applied to the
/// snapshot's sampling, are (the headline tests above).
#[test]
fn snapshot_reproduces_the_notebook() {
    let s = SNAPSHOT;
    let clean = s.clean - s.clean_resonance_broken;
    assert_reproduces(
        "notebook clean ejections",
        clean,
        s.runs,
        NOTEBOOK_CLASSES[0],
        N_NOTEBOOK,
        0.947,
    );
    let p = PUBLISHED;
    assert_miss("paper clean rate", clean, s.runs, p.clean, p.runs, 0.446);
    assert_miss(
        "paper ejection rate",
        s.ejected,
        s.runs,
        p.ejected,
        p.runs,
        0.819,
    );
    assert_sample_matches(snapshot_ensemble(), &s);
}

/// The launcher's 15,000 yr schedule on its own (paper's 0.05 criterion):
/// 2,204 ejections in 1,024,985 runs against 2,680 in 1,050,040 on the
/// paper's 60,000 yr schedule (0.84×), 1,354 clean (0.75× the published
/// rate) and a messy share of 38.6% (published 32.9%, 4.1σ). Why the
/// shorter run ejects less has not been isolated; it differs both in how
/// long Planet 9 coasts from its uniform true longitude before the star
/// appears (3,750 against 15,000 yr) and in how long after the passage the
/// eccentricity is read.
#[test]
fn launcher_schedule_with_the_paper_criterion() {
    let (s, p) = (SNAPSHOT_ABSOLUTE, PUBLISHED);
    assert_miss("clean rate", s.clean, s.runs, p.clean, p.runs, 0.751);
    assert_miss("messy share", s.messy, s.ejected, p.messy, p.ejected, 1.171);
    let schedule_only = (s.ejected / s.runs) / (AUTHOR.ejected / AUTHOR.runs);
    assert!((schedule_only - 0.842).abs() < 0.005, "{schedule_only}");
    let e = snapshot_ensemble().reclassified(MessyCriterion::AbsoluteDe);
    assert_sample_matches(&e, &s);
}

/// The notebook's other three classes count every run, not only the
/// ejections, so they need the known planets integrated in every run; we
/// did that for 50,000 flybys. Shares, ours against the notebook's:
/// - known planets perturbed (10% criterion) or ejected: 4.17% against
///   3.94% (40,428), ratio 1.056, 2.4σ: reproduced, narrowly;
/// - off resonance (the repository's 5% test, no planet perturbed): 3.60%
///   against 2.50% (25,669), ratio 1.44: NOT reproduced. Our planets
///   start at J2000 (the repository's at 2020-01-01, another phase of the
///   20 kyr libration, and the test is relative to |φ|) and move under a
///   Wisdom–Holman map with heliocentric osculating elements; which of
///   these the test is sensitive to has not been isolated;
/// - clean ejections 37 (850 scales to 41) and no effect 92.2% (93.5%).
#[test]
fn snapshot_four_classes_against_the_notebook() {
    let n = SNAPSHOT_CLASSES_N as f64;
    let [clean, off_resonance, perturbed, none] = SNAPSHOT_CLASSES;
    assert_eq!(clean + off_resonance + perturbed + none, n);
    let nb = NOTEBOOK_CLASSES;
    assert_eq!(nb.iter().sum::<f64>(), N_NOTEBOOK);
    assert_reproduces("perturbed", perturbed, n, nb[2], N_NOTEBOOK, 1.056);
    assert_miss("off resonance", off_resonance, n, nb[1], N_NOTEBOOK, 1.438);
    assert!(reproduces(clean, n, nb[0], N_NOTEBOOK));
    assert!((none / n - 0.922).abs() < 0.001 && (nb[3] / N_NOTEBOOK - 0.935).abs() < 0.001);
}

// ============== ALTERNATIVE: the ASSUMED population, Salpeter 0.1–10 M☉
//
// Our reading of the paper's text before the repository was found (the
// former headline; values unchanged): Rayleigh σ = 21 km/s untruncated, a
// Salpeter IMF on 0.1–10 M☉ (the paper gives no limits), an aim point
// uniform in area within 1 kAU.

/// Table 1 and Eq. 10 for the assumed population: N is 0.52–0.57 ×
/// published, Γ = 1.81e-12 yr⁻¹ (2.95×), P = 0.81%.
#[test]
fn assumed_population_closed_forms() {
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
    let p = p_at_least_one(expected_flybys_within(1000.0, &Population::STATED));
    assert!((p - 0.587).abs() < 0.005, "P(<1 kAU) = {p}");
    let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU, &Population::STATED);
    assert!(
        (gamma / 6.12e-13 / 2.953 - 1.0).abs() < 0.01,
        "Γ = {gamma:e}"
    );
    let p = p_at_least_one(gamma * AGE_YR);
    assert!((p - 0.0081).abs() < 0.0002, "P = {p}");
}

/// Assumed population, Sect. 3.1 rates: ejection 0.722% (7,582), ratio
/// 2.75; clean 0.527% (5,538), ratio 3.00. Stars above 1 M☉ (4% of draws)
/// cause most of those ejections.
#[test]
fn assumed_population_rates() {
    let (s, p) = (STATED, PUBLISHED);
    assert_miss("ejection rate", s.ejected, N_FULL, p.ejected, N_FULL, 2.751);
    assert_miss("clean rate", s.clean, N_FULL, p.clean, N_FULL, 2.997);
    let e = stated_ensemble();
    assert_matches_full(
        "ejection rate",
        e.ejection_rate(),
        s.ejected / N_FULL,
        e.n_runs,
    );
    assert_matches_full("clean rate", e.clean_rate(), s.clean / N_FULL, e.n_runs);
}

/// Assumed population, shares: messy 27.0% (ratio 0.82); messy sunward
/// 96.4% and beyond 200 AU 87.4% (0.98, 0.95); clean sunward-and-far
/// 43.1% (1.35); 655 of 5,538 clean ejections (11.8%) break the resonance.
/// Mutual planetary gravity changes 496 of 7,582 labels against Sun-only
/// tracers (2,034 messy).
#[test]
fn assumed_population_shares() {
    let (s, p) = (STATED, PUBLISHED);
    assert_miss("messy share", s.messy, s.ejected, p.messy, p.ejected, 0.818);
    assert!((s.messy_sun_only - s.messy).abs() < 15.0);
    assert!((s.label_changed / s.ejected - 0.065).abs() < 0.001);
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
    assert_miss(
        "clean both",
        s.clean_both,
        s.clean,
        p.clean_both,
        p.clean,
        1.352,
    );
    assert!((s.clean_resonance_broken / s.clean - 0.118).abs() < 0.001);
}

/// Assumed population, Tables 2 and 3: cross-section success 30.9% (ratio
/// 1.39) and share 1.39% of all (2.97); P9 / Solar / Hybrid 81.8 / 17.3 /
/// 1.0% (1.38, 0.54, 0.11).
#[test]
fn assumed_population_tables_2_and_3() {
    let (s, p) = (STATED, PUBLISHED);
    assert_miss("cross success", s.p9, s.cross(), p.p9, p.cross(), 1.391);
    assert_miss("cross share", s.cross(), N_FULL, p.cross(), N_FULL, 2.971);
    assert_miss("P9", s.p9, s.clean, p.p9, p.clean, 1.377);
    assert_miss("Solar", s.solar, s.clean, p.solar, p.clean, 0.534);
    assert_miss("Hybrid", s.hybrid, s.clean, p.hybrid, p.clean, 0.114);
}

/// Assumed population, Eq. 4: with the paper's N(<1 kAU) = 1.69 and our
/// rates, 0.891% and 1.220% (ratios 3.00, 2.75); with our own N = 0.88 as
/// well, 0.466% and 0.638%.
#[test]
fn assumed_population_eq4() {
    let clean = 1.69 * STATED.clean / N_FULL;
    let any = 1.69 * STATED.ejected / N_FULL;
    assert!((clean - 0.00891).abs() < 2e-5, "clean {clean}");
    assert!((any - 0.01220).abs() < 2e-5, "any {any}");
    let n1000 = expected_flybys_within(B_MAX_AU, &Population::STATED);
    assert!((n1000 * STATED.clean / N_FULL - 0.00466).abs() < 2e-5);
    assert!((n1000 * STATED.ejected / N_FULL - 0.00638).abs() < 2e-5);
}

/// The assumed population's default sample, checked on every class.
#[test]
fn assumed_population_default_sample() {
    assert_sample_matches(stated_ensemble(), &STATED);
}

// ------------------------- INFERRED population: Salpeter cut at 1 M☉
//
// Not stated by the paper; chosen after seeing the statistics of the
// assumed population. These tests record what the paper's numbers would
// look like IF its IMF were cut at ~1 M☉ (everything else as assumed).
// The repository shows the cut is at 3 M☉ with speeds truncated below at
// 10 km/s: the inference had the direction right, not the mechanism.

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
    assert!((c.clean_resonance_broken / c.clean - 0.103).abs() < 0.001);
    assert!((c.messy_sun_only - c.messy).abs() < 10.0);
    assert!((c.label_changed / c.ejected - 0.057).abs() < 0.001);
    // Closed form: Table 1 is unchanged (same speeds), Γ drops to 0.56×.
    let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU, &Population::CAPPED_1MSUN);
    assert!(
        (gamma / 6.12e-13 / 0.564 - 1.0).abs() < 0.01,
        "Γ = {gamma:e}"
    );
}

/// The inferred population's default 20,000-flyby sample agrees with its
/// full-scale counts.
#[test]
fn inferred_capped_1msun_default_sample() {
    assert_sample_matches(capped_ensemble(), &CAPPED);
}

// -------------------------------------------------------- full scale

/// Print an ensemble and check it against recorded counts, to ±3 counts:
/// separately compiled binaries have flipped one or two borderline runs at
/// the last-bit level.
fn check_counts(s: &EnsembleSummary, c: &Counts) {
    println!(
        "runs {} ejected {} clean {} messy {} P9 {} Solar {} Hybrid {} cross-no-impact {} \
         messy-sunward {} messy-beyond-200 {} clean-both {} clean-resonance-broken {} \
         Sun-only-messy {} label-changed {}",
        s.n_runs,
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
    assert_eq!(s.n_runs as f64, c.runs);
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
        (s.n_clean_resonance_broken, c.clean_resonance_broken),
        (s.n_messy_sun_only, c.messy_sun_only),
        (s.n_label_changed, c.label_changed),
    ];
    for (k, (got, want)) in counts.iter().enumerate() {
        assert!(
            (*got as f64 - want).abs() <= 3.0,
            "count {k}: {got} vs {want}"
        );
    }
}

/// Our Fig. 3 curve (any ejection, % per 100 AU bin of closest approach to
/// Planet 9) over the published one read off the figure: ~1.7% at
/// 100–200 AU, ~0.4% at 400–500 AU, ~0.12% at 900–1000 AU.
fn fig3_ratios(s: &EnsembleSummary) -> [f64; 3] {
    let curve = s.fig3_curve(20);
    [(1, 1.7), (4, 0.4), (9, 0.12)].map(|(bin, published)| curve[bin].1 / published)
}

/// Full scale, HEADLINE [`Setup::AUTHOR_CODE`]: 1,050,040 flybys (10 min
/// at 6 threads); the AUTHOR counts above, and AUTHOR_RELATIVE from the
/// same ensemble. Its Fig. 3 is 0.93 / 0.70 / 0.92 × the published curve
/// at the three read-off points (read to perhaps ±20%).
#[test]
#[ignore]
fn paper_scale_author_code() {
    let s = run_ensemble_with(PAPER_N_RUNS, SEED, &Setup::AUTHOR_CODE);
    check_counts(&s, &AUTHOR);
    for (r, want) in fig3_ratios(&s).iter().zip([0.93, 0.70, 0.92]) {
        assert!((r - want).abs() < 0.03, "Fig. 3 ratio {r} vs {want}");
    }
    check_counts(
        &s.reclassified(MessyCriterion::RelativeDe),
        &AUTHOR_RELATIVE,
    );
}

/// Notebook scale, [`Setup::AUTHOR_CODE_SNAPSHOT`]: 1,024,985 flybys
/// (3 min at 6 threads); the SNAPSHOT counts above, and SNAPSHOT_ABSOLUTE
/// from the same ensemble.
#[test]
#[ignore]
fn notebook_scale_author_code_snapshot() {
    let s = run_ensemble_with(SNAPSHOT_N_RUNS, SEED, &Setup::AUTHOR_CODE_SNAPSHOT);
    check_counts(&s, &SNAPSHOT);
    check_counts(
        &s.reclassified(MessyCriterion::AbsoluteDe),
        &SNAPSHOT_ABSOLUTE,
    );
}

/// The repository's four classes, which need the known planets integrated
/// in every run: 50,000 flybys of the snapshot setup (19 min at 6
/// threads), compared with the notebook's shares of 1,024,985.
#[test]
#[ignore]
fn snapshot_four_classes() {
    let setup = Setup {
        planets_in_every_run: true,
        ..Setup::AUTHOR_CODE_SNAPSHOT
    };
    let s = run_ensemble_with(SNAPSHOT_CLASSES_N, SEED, &setup);
    let clean = s.n_clean - s.n_clean_resonance_broken;
    let ours = [
        clean,
        s.n_resonance_only,
        s.n_known_perturbed,
        s.n_runs - clean - s.n_resonance_only - s.n_known_perturbed,
    ];
    println!("clean / off resonance / known planets perturbed / no effect: {ours:?}");
    assert_eq!(s.n_planets_integrated, s.n_runs);
    for (got, want) in ours.iter().zip(SNAPSHOT_CLASSES) {
        assert!((*got as f64 - want).abs() <= 3.0, "{got} vs {want}");
    }
}

/// Full scale, ASSUMED [`Population::STATED`]: 1,050,040 flybys (about an
/// hour at 3–4 threads); the STATED counts above. Fig. 3 is 2.5–3.4× the
/// published curve.
#[test]
#[ignore]
fn paper_scale_stated_population() {
    let s = run_ensemble(PAPER_N_RUNS, SEED, &Population::STATED);
    check_counts(&s, &STATED);
    for r in fig3_ratios(&s) {
        assert!(r > 2.0 && r < 4.0, "Fig. 3 ratio {r}");
    }
}

/// Full scale, INFERRED [`Population::CAPPED_1MSUN`] (27 min at 3
/// threads); the CAPPED counts above. Its Fig. 3 is within 0.67–1.5× of
/// the published curve at the three read-off points.
#[test]
#[ignore]
fn paper_scale_capped_1msun() {
    let s = run_ensemble(PAPER_N_RUNS, SEED, &Population::CAPPED_1MSUN);
    check_counts(&s, &CAPPED);
    for r in fig3_ratios(&s) {
        assert!(r > 0.67 && r < 1.5, "Fig. 3 ratio {r}");
    }
}
