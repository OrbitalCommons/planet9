//! Headline numbers of de la Fuente Marcos & de la Fuente Marcos (2021),
//! "Memories of past close encounters in extreme trans-Neptunian space"
//! (arXiv:2102.02220). Published values and their locations are in the crate
//! doc and the `PUBLISHED_*` / `Q*` constants.

use std::sync::OnceLock;

use p9_2021_close_encounters::data::TABLE_B1;
use p9_2021_close_encounters::search::{medians, random_search, SearchOutcome};
use p9_2021_close_encounters::{
    pericentre_hill_radius, period_years, PublishedExperiment, PUBLISHED_APHELION_COUNTS,
    PUBLISHED_E_RANGE, PUBLISHED_FRACTION_OF_FIVE, PUBLISHED_HILL, PUBLISHED_MEDIANS_200,
    PUBLISHED_MEDIANS_300, PUBLISHED_MEDIANS_400, PUBLISHED_PERIOD_RANGE_YR,
    PUBLISHED_RATIO_300_400, PUBLISHED_TRIALS, Q200, Q300, Q400, Q500, Q600,
};

/// Reduced scale for the default suite: 10⁸ trials (1/200 of the paper).
const REDUCED_TRIALS: u64 = 100_000_000;
/// Scale of the `#[ignore]` run: 2×10⁹ trials (1/10 of the paper).
const LONG_TRIALS: u64 = 2_000_000_000;
const SEED: u64 = 1;

fn q300_reduced() -> &'static SearchOutcome {
    static RUN: OnceLock<SearchOutcome> = OnceLock::new();
    RUN.get_or_init(|| random_search(Q300.experiment, &TABLE_B1, REDUCED_TRIALS, SEED))
}

/// Rescaled count, with the published value expected inside `k` Poisson
/// standard deviations of our own count (σ = √hits, rescaled).
fn assert_count_within(out: &SearchOutcome, p: PublishedExperiment, k: f64) -> f64 {
    let scaled = out.hits_scaled_to(PUBLISHED_TRIALS);
    let sigma = (out.hits.len().max(1) as f64).sqrt() * PUBLISHED_TRIALS / out.trials as f64;
    assert!(
        (scaled - p.recorded as f64).abs() <= k * sigma,
        "q_p > {}: ours {scaled:.0} ± {sigma:.0} vs published {}",
        p.experiment.q_min_au,
        p.recorded
    );
    scaled
}

/// Medians within per-element tolerances. The recorded-orbit distributions
/// have 16–84% half-widths (Table 1, q_p > 300) of ~80 AU in a, ~0.15 in e,
/// ~55° in Ω and ~130° in ω; i is skewed (20 +34 −8°), so we take its wide
/// upper side, 34°. The median's standard error is ~1.25 × half-width / √n,
/// i.e. for n ≈ 100 ~10 AU, 0.02, 4.3°, 7°, 16°. The tolerances are ~3 of
/// those, plus a floor for the paper's rounding.
fn assert_medians(ours: [f64; 5], published: [f64; 5], tol: [f64; 5]) {
    let names = ["a", "e", "i", "node", "peri"];
    for k in 0..5 {
        assert!(
            (ours[k] - published[k]).abs() <= tol[k],
            "median {}: ours {:.3} vs published {} (tol {})",
            names[k],
            ours[k],
            published[k],
            tol[k]
        );
    }
}

/// Sect. 3 / Fig. 1: 20304 recorded orbits for q_p > 300 AU in 2×10¹⁰ trials.
/// At 10⁸ trials we expect ~100 hits; published must lie within 3σ Poisson.
#[test]
fn q300_recorded_orbits_reduced() {
    assert_count_within(q300_reduced(), Q300, 3.0);
}

/// Table 1, q_p > 300 AU column: medians of the recorded orbits.
#[test]
fn q300_medians_reduced() {
    assert_medians(
        medians(&q300_reduced().hits),
        PUBLISHED_MEDIANS_300,
        [30.0, 0.06, 13.0, 25.0, 50.0],
    );
}

/// Sect. 3: 9, 18 and 23 ETNOs have Q below 300, 400 and 500 AU.
///
/// From Table B.1 as printed we get 7, 18 and 22. NOT reproduced at 300 and
/// 500 AU (ratios 0.78 and 0.96): two objects sit just above 300 AU
/// (Q = 303.3 and 307.7 AU) and one just above 500 AU (517.1 AU), so the
/// census was probably taken from a different (e.g. heliocentric) solution.
#[test]
fn aphelion_census() {
    let ours: Vec<usize> = PUBLISHED_APHELION_COUNTS
        .iter()
        .map(|&(q, _)| TABLE_B1.iter().filter(|r| r.aphelion() < q).count())
        .collect();
    assert_eq!(ours, vec![7, 18, 22]);
    assert_eq!(PUBLISHED_APHELION_COUNTS[1].1, ours[1]);
}

/// Abstract / Sect. 1: eccentricities in 0.69–0.97. Table B.1 gives
/// 0.6927–0.9766; the paper truncates rather than rounds the maximum, so the
/// tolerance is one unit in the last quoted digit.
#[test]
fn eccentricity_range() {
    let e_min = TABLE_B1.iter().map(|r| r.e).fold(f64::INFINITY, f64::min);
    let e_max = TABLE_B1.iter().map(|r| r.e).fold(0.0, f64::max);
    assert!((e_min - PUBLISHED_E_RANGE.0).abs() < 0.01, "{e_min}");
    assert!((e_max - PUBLISHED_E_RANGE.1).abs() < 0.01, "{e_max}");
}

/// Sect. 2: periods 1867–50116 yr. NOT reproduced from Table B.1: Kepler's
/// law on the barycentric a gives 1840 yr (2013 GP136, ratio 0.986) and
/// 60946 yr (2014 FE72, a = 1549 AU, ratio 1.22). 50116 yr needs a ≈ 1359 AU,
/// so the paper's periods come from another orbit solution than Table B.1.
#[test]
fn period_range_from_table_b1() {
    let a_min = TABLE_B1.iter().map(|r| r.a).fold(f64::INFINITY, f64::min);
    let a_max = TABLE_B1.iter().map(|r| r.a).fold(0.0, f64::max);
    let (p_min, p_max) = (period_years(a_min), period_years(a_max));
    assert!(
        (p_min / PUBLISHED_PERIOD_RANGE_YR.0 - 0.986).abs() < 0.005,
        "{p_min}"
    );
    assert!(
        (p_max / PUBLISHED_PERIOD_RANGE_YR.1 - 1.216).abs() < 0.005,
        "{p_max}"
    );
}

/// Sect. 4: a group of ≥ 5 ETNOs is "at least 13% of the sample" of 39
/// (Sect. 2.2). 5/39 = 12.8%; tolerance is the rounding to whole percent.
#[test]
fn five_is_thirteen_percent() {
    assert_eq!(TABLE_B1.len(), 39);
    let f = 5.0 / TABLE_B1.len() as f64;
    assert!((f - PUBLISHED_FRACTION_OF_FIVE).abs() <= 0.005, "{f}");
}

/// Sect. 2.2: the sample is the ETNOs with q > 30 AU and a > 150 AU.
#[test]
fn table_b1_meets_the_sample_definition() {
    for r in TABLE_B1 {
        assert!(r.a > 150.0 && r.a * (1.0 - r.e) > 30.0, "{}", r.name);
    }
}

/// Sect. 2.1: 4.5 AU (2 M⊕, a = 400, e = 0.1) and 9.2 AU (5 M⊕, a = 542,
/// e = 0.01), reproduced at pericentre to the quoted 0.05 AU rounding.
/// Appendix E's 2.2 AU (1 M⊕, a = 200, e = 0.1) is NOT: we get 1.80 AU
/// (ratio 0.82); 2.2 AU is the value at aphelion, a(1 + e) = 220 AU.
#[test]
fn hill_radii() {
    let ours: Vec<f64> = PUBLISHED_HILL
        .iter()
        .map(|&(m, a, e, _)| pericentre_hill_radius(m, a, e))
        .collect();
    for k in 0..2 {
        assert!((ours[k] - PUBLISHED_HILL[k].3).abs() <= 0.05, "{ours:?}");
    }
    assert!(
        (ours[2] / PUBLISHED_HILL[2].3 - 0.82).abs() < 0.01,
        "{ours:?}"
    );
}

/// Paper-scale check at 1/10 of the paper (2×10⁹ trials per experiment, five
/// experiments, ~11 min on 20 cores): counts within 3σ Poisson of ours, the
/// 300/400 ratio, and the q_p > 300, q_p > 400 and Appendix E medians.
///
/// Seed 1 gives 20070 / 5440 / 2630 / 40 / 7340 (q_p > 300/400/500/600/200)
/// against 20304 / 5671 / 2635 / 56 / 8234, and a 300/400 ratio of 3.69.
/// Appendix E (q_p > 200 AU, 2 AU) is NOT reproduced: 7340 ± 271 against
/// 8234 is a ratio of 0.89, 3.3σ low; its medians do match. We do not know
/// the cause; the 2 AU threshold is the one most sensitive to how the
/// synthetic ETNOs are drawn (see `search::SYNTHETIC_POOL`).
#[test]
#[ignore = "about 11 minutes on 20 cores"]
fn all_experiments_long() {
    let run = |p: PublishedExperiment| random_search(p.experiment, &TABLE_B1, LONG_TRIALS, SEED);
    let o300 = run(Q300);
    let o400 = run(Q400);
    let n300 = assert_count_within(&o300, Q300, 3.0);
    let n400 = assert_count_within(&o400, Q400, 3.0);
    // Ratio: relative error √(1/N300 + 1/N400) ≈ 0.05 at this scale; 3σ.
    let ratio = n300 / n400;
    assert!(
        (ratio / PUBLISHED_RATIO_300_400 - 1.0).abs() < 0.15,
        "ratio {ratio:.2}"
    );
    assert_medians(
        medians(&o300.hits),
        PUBLISHED_MEDIANS_300,
        [15.0, 0.03, 4.0, 10.0, 20.0],
    );
    assert_medians(
        medians(&o400.hits),
        PUBLISHED_MEDIANS_400,
        [30.0, 0.04, 6.0, 15.0, 40.0],
    );
    for p in [Q500, Q600] {
        assert_count_within(&run(p), p, 3.0);
    }
    let o200 = run(Q200);
    // Not reproduced: assert the ratio we get, 0.89, within its 3σ Poisson
    // band (√734 / 734 ≈ 3.7%, so ±0.10).
    let r200 = o200.hits_scaled_to(PUBLISHED_TRIALS) / Q200.recorded as f64;
    assert!((r200 - 0.89).abs() < 0.10, "q_p > 200 ratio {r200:.3}");
    assert_medians(
        medians(&o200.hits),
        PUBLISHED_MEDIANS_200,
        [20.0, 0.04, 6.0, 20.0, 40.0],
    );
}
