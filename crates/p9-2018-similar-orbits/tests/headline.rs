//! Headline numbers of Khain et al. (2018), arXiv:1810.10084, ours vs
//! published. Locations in the paper are given on each test.

use p9_2018_similar_orbits::elements::{
    ae_max_fractional_deviation, angle_range_deg, diameter_km, mean_pairwise_angle_separation_deg,
    small_mass_fractions, ASSUMED_ALBEDO, P9_ANTIALIGNED_A_AU, P9_TEST_E,
    PUBLISHED_AE_VARIATION_FRACTION, PUBLISHED_ANGLE_RANGE_DEG, PUBLISHED_ANGLE_VARIATION_DEG,
    PUBLISHED_NEPTUNE_2_27_A_AU, PUBLISHED_P9_ANTIALIGNED_Q_AU, PUBLISHED_SMALL_MASS_FRACTION,
    TRIPLET,
};
use p9_2018_similar_orbits::metric::{
    dlfm_fraction_below, triplet_mean_distance, Metric, PAPER_TRIALS,
    PUBLISHED_DLFM_A_ONLY_FRACTION, PUBLISHED_DLFM_FULL_FRACTION,
};
use p9_core::analysis::resonance::resonance_semi_major_axis;
use p9_core::constants::A_NEPTUNE_AU;

/// Table 1: q = a(1 − e) and Q = a(1 + e). Tolerance 0.3%: the published
/// q/Q are rounded and, for 2013 UH15, quoted from a different fit epoch
/// (Table 1 note); the largest gap is UH15's q, 35.07 vs 35.0 (0.19%).
#[test]
fn table1_perihelion_and_aphelion() {
    for o in &TRIPLET {
        let rq = o.perihelion() / o.published_q;
        let rq_big = o.aphelion() / o.published_aphelion;
        assert!((rq - 1.0).abs() < 3e-3, "{} q ratio {rq}", o.name);
        assert!((rq_big - 1.0).abs() < 3e-3, "{} Q ratio {rq_big}", o.name);
    }
}

/// Abstract: (i, ω, Ω) "vary by 6, 15, and 49 deg". Ours (mean pairwise
/// separation): 6.07, 14.83, 49.08. Tolerance 0.5 deg = the rounding of
/// whole-degree published values.
#[test]
fn abstract_angle_variation() {
    let ours = mean_pairwise_angle_separation_deg();
    for (o, p) in ours.iter().zip(PUBLISHED_ANGLE_VARIATION_DEG) {
        assert!((o - p).abs() < 0.5, "ours {o:.2} vs published {p}");
    }
}

/// Section 5 [1]: ranges of "9, 20, and ∼70 degrees". Ours: 9.11, 22.24,
/// 73.64. The 20 and ∼70 are loose roundings in the paper (ω is 2.2 deg
/// over, Ω 3.6 deg over, ratios 1.11 and 1.05), so the tolerance is 4 deg.
#[test]
fn conclusion_angle_ranges() {
    let ours = angle_range_deg();
    for (o, p) in ours.iter().zip(PUBLISHED_ANGLE_RANGE_DEG) {
        assert!((o - p).abs() < 4.0, "ours {o:.2} vs published {p}");
    }
    assert!((ours[0] - 9.0).abs() < 0.5);
}

/// Section 2.2: (a, e) vary "by less than about 2 percent". The largest
/// deviation from the triplet mean is 0.79% in a and 2.45% in e (QV89's
/// e = 0.767). The a claim holds; e sits at "about 2 percent", 1.2× the
/// quoted figure, so the e check allows 2.5%.
#[test]
fn ae_within_about_two_percent() {
    let (da, de) = ae_max_fractional_deviation();
    assert!(da < PUBLISHED_AE_VARIATION_FRACTION, "a dev {da}");
    assert!((0.020..0.025).contains(&de), "e dev {de}");
}

/// Section 2.2: diameters 280 / 110 / 120 km at albedo 10%. Ours 277.7 /
/// 108.0 / 121.2 km. Tolerance 2.5%: the published sizes are rounded to
/// 10 km (worst case QU89, 108.0 vs 110, 1.8%).
#[test]
fn diameters_at_ten_percent_albedo() {
    for o in &TRIPLET {
        let d = diameter_km(o.h_mag, ASSUMED_ALBEDO);
        let r = d / o.published_diameter_km;
        assert!(
            (r - 1.0).abs() < 0.025,
            "{}: {d:.1} km, ratio {r:.3}",
            o.name
        );
    }
}

/// Section 2.2: "the two smaller objects ... have about 15% the mass of the
/// largest object". Individually they are 8.3% (UH15) and 5.9% (QU89); only
/// the combined 14.2% matches, so that is what is asserted (tolerance 1.5
/// percentage points for "about"). Per-object the claim misses by ~2×.
#[test]
fn small_objects_mass_fraction() {
    let m = small_mass_fractions();
    let combined = m[0] + m[1];
    assert!(
        (combined - PUBLISHED_SMALL_MASS_FRACTION).abs() < 0.015,
        "combined {combined:.3}"
    );
    assert!(m.iter().all(|&f| f < 0.1), "per object {m:?}");
}

/// Section 4.1: the 2:27 Neptune commensurability is at "about a = 170 AU".
/// Ours 170.5 AU; tolerance 1 AU for "about".
#[test]
fn neptune_2_27_resonance_location() {
    let a = resonance_semi_major_axis(27, 2, A_NEPTUNE_AU);
    assert!((a - PUBLISHED_NEPTUNE_2_27_A_AU).abs() < 1.0, "a = {a:.2}");
}

/// Section 4.2.1: the a9 = 315 AU, e9 = 0.5 planet has "q9 ∼ 150 AU";
/// ours 157.5 AU (ratio 1.05), tolerance 10 AU for "∼". The 5:2 location
/// (Figure 13; no number in the paper) lands within 1 AU of QV89's a.
#[test]
fn antialigned_planet_nine_perihelion_and_5_2() {
    let q9 = P9_ANTIALIGNED_A_AU * (1.0 - P9_TEST_E);
    assert!(
        (q9 - PUBLISHED_P9_ANTIALIGNED_Q_AU).abs() < 10.0,
        "q9 = {q9}"
    );
    let a52 = resonance_semi_major_axis(2, 5, P9_ANTIALIGNED_A_AU);
    assert!((a52 - TRIPLET[1].a).abs() < 1.0, "5:2 at {a52:.2}");
}

/// 20× the paper's 125,000 control triplets keeps our own sampling error
/// at ~0.6% (Eq. 1) and ~12% (Eq. 2); the run takes ~1 s in release.
const CONTROL_TRIALS: usize = 20 * PAPER_TRIALS;

/// Section 3.2, Eq. (1): 0.9096% of dlFM triplets are more similar than
/// the observed one. Ours 1.089%, ratio 1.20. The paper's own binomial
/// error (1137 hits) is 3%, so the 20% excess is a model difference, not traced to a specific cause. Cross-element clone correlations alone
/// cannot change the mean of this separable metric (see clone_audit). Asserted: ratio in [1.1, 1.3].
#[test]
fn dlfm_full_metric_fraction() {
    let d = triplet_mean_distance(PAPER_TRIALS, Metric::Full, 1);
    let f = dlfm_fraction_below(d, CONTROL_TRIALS, Metric::Full, 2);
    let ratio = f / PUBLISHED_DLFM_FULL_FRACTION;
    assert!(
        (1.1..1.3).contains(&ratio),
        "fraction {f:.5}, ratio {ratio:.3}"
    );
}

/// Section 3.2, Eq. (2): 0.01% of dlFM triplets are more similar in a alone.
/// NOT reproduced: ours 0.036%, ratio 3.6 (2.2 using the best-fit elements
/// without clones). The a-only threshold is dominated by 2013 UH15's
/// σ_a = 1.7 AU; the paper's own clone a-spread for UH15 (from its refit,
/// covariance unpublished) sets the threshold and the paper's 0.01% is only
/// ~12 hits in 125,000. Asserted: ratio in [2.5, 5].
#[test]
fn dlfm_a_only_fraction() {
    let d = triplet_mean_distance(PAPER_TRIALS, Metric::SemiMajorAxisOnly, 1);
    let f = dlfm_fraction_below(d, CONTROL_TRIALS, Metric::SemiMajorAxisOnly, 2);
    let ratio = f / PUBLISHED_DLFM_A_ONLY_FRACTION;
    assert!(
        (2.5..5.0).contains(&ratio),
        "fraction {f:.6}, ratio {ratio:.3}"
    );
}
