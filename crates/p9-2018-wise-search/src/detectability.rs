//! W1 detectability of a Planet Nine and the maximum heliocentric distance at
//! which a planet of a given mass crosses the WISE W1 depth.
//!
//! The detectability question reduces to: at what heliocentric distance does
//! the modelled W1 magnitude (thermal + reflected, `thermal_model`) equal the
//! survey depth? Because W1 magnitude increases (faints) monotonically with
//! distance, there is a single finite cross-over distance for any mass whose
//! near-Sun magnitude is brighter than the depth — the maximum detectable
//! distance. It is found by bisection.

use p9_core::analysis::thermal::max_detectable_distance as core_max_detectable_distance;

use crate::survey_model::WiseSurvey;
use crate::thermal_model::{w1_magnitude, P9Thermal};

/// Whether a P9 of `mass_earth` at `distance_au` is brighter than the WISE W1
/// depth (i.e. its modelled W1 magnitude is at or below `survey.w1_depth`).
pub fn is_detectable_w1(survey: &WiseSurvey, mass_earth: f64, distance_au: f64) -> bool {
    w1_magnitude(mass_earth, distance_au) <= survey.w1_depth
}

/// Maximum heliocentric distance (AU) at which a P9 of `mass_earth` reaches
/// the WISE W1 depth, found by bisection on the monotone magnitude–distance
/// relation. Returns `None` if even the nearest distance considered
/// (`d_min`) is already fainter than the depth (the planet is undetectable at
/// any distance in the search range).
pub fn max_detectable_distance(survey: &WiseSurvey, mass_earth: f64) -> Option<f64> {
    core_max_detectable_distance(50.0, 50_000.0, survey.w1_depth, |d| {
        w1_magnitude(mass_earth, d)
    })
}

/// Per-position W1 detection probability: the magnitude-efficiency at the
/// planet's modelled W1 magnitude, gated by the actual tile footprint.
pub fn detection_probability(
    survey: &WiseSurvey,
    p9: &P9Thermal,
    ra_deg: f64,
    dec_deg: f64,
) -> f64 {
    let footprint = if survey.in_footprint(ra_deg, dec_deg) {
        1.0
    } else {
        0.0
    };
    survey.detection_efficiency(p9.w1_magnitude()) * footprint
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nearby_massive_planet_is_detectable() {
        let survey = WiseSurvey::default();
        // A 15 M⊕ planet at 180 AU is brighter than the W1 depth in reflected
        // light (the cold-body W1 signal; see thermal_model docs).
        assert!(is_detectable_w1(&survey, 15.0, 180.0));
    }

    #[test]
    fn distant_low_mass_planet_is_not_detectable() {
        let survey = WiseSurvey::default();
        // A 5 M⊕ planet at 1000 AU is far below the W1 depth.
        assert!(!is_detectable_w1(&survey, 5.0, 1000.0));
    }

    #[test]
    fn max_distance_is_finite_and_decreases_with_mass() {
        let survey = WiseSurvey::default();
        let d_heavy = max_detectable_distance(&survey, 15.0).expect("heavy detectable");
        let d_light = max_detectable_distance(&survey, 8.0).expect("light detectable");
        assert!(d_heavy.is_finite() && d_light.is_finite());
        // A more massive (larger, brighter) planet is detectable farther out.
        assert!(
            d_heavy > d_light,
            "heavier planet reaches farther: {d_heavy:.0} vs {d_light:.0} AU"
        );
        // The WISE W1 cold-body exclusion reaches the low hundreds of AU.
        assert!(
            (100.0..400.0).contains(&d_heavy),
            "d_max(15 M⊕) = {d_heavy:.0} AU"
        );
    }

    /// Pin the documented reflected-light W1 reach (REPRODUCTION_NOTES §13):
    /// ≈185 AU at 5 M⊕ and ≈220 AU at 18 M⊕ with the geometric-albedo
    /// opposition flux law and the labelled W1-BAND albedo (0.10; the CH₄
    /// ν₃ band suppresses ice-giant reflectance far below the V-band 0.41).
    #[test]
    fn reach_values_match_documented_reproduction_notes() {
        let survey = WiseSurvey::default();
        let d5 = max_detectable_distance(&survey, 5.0).expect("5 Me detectable");
        let d18 = max_detectable_distance(&survey, 18.0).expect("18 Me detectable");
        assert!((d5 - 185.2).abs() < 3.0, "reach(5 M⊕) = {d5:.1} AU");
        assert!((d18 - 220.1).abs() < 3.0, "reach(18 M⊕) = {d18:.1} AU");
    }

    /// The reach's albedo-band sensitivity, propagated explicitly: reach
    /// ∝ p^{1/4}, spanning ~0.74x (CH₄-dark 0.03) to ~1.42x (bright 0.41)
    /// of the default — the dominant systematic on the WISE exclusion.
    #[test]
    fn reach_albedo_sensitivity_spans_documented_range() {
        use crate::thermal_model::{P9Thermal, W1_ALBEDO_BRIGHT, W1_ALBEDO_DARK};
        let survey = WiseSurvey::default();
        let reach_with = |albedo: f64| {
            crate::detectability::core_max_detectable_distance(
                50.0,
                50_000.0,
                survey.w1_depth,
                |d| P9Thermal::new(10.0, d).with_albedo(albedo).w1_magnitude(),
            )
            .expect("detectable somewhere in range")
        };
        let dark = reach_with(W1_ALBEDO_DARK);
        let default = reach_with(crate::thermal_model::W1_ALBEDO_DEFAULT);
        let bright = reach_with(W1_ALBEDO_BRIGHT);
        assert!(dark < default && default < bright);
        assert!(
            (dark / default - 0.74).abs() < 0.03 && (bright / default - 1.42).abs() < 0.05,
            "p^(1/4) scaling: {dark:.0} / {default:.0} / {bright:.0} AU"
        );
    }

    #[test]
    fn crossover_magnitude_equals_depth() {
        let survey = WiseSurvey::default();
        let d = max_detectable_distance(&survey, 12.0).expect("detectable");
        let m = w1_magnitude(12.0, d);
        assert!((m - survey.w1_depth).abs() < 1e-2, "W1({d:.1} AU) = {m:.3}");
    }

    #[test]
    fn footprint_gates_detection_probability() {
        let survey = WiseSurvey::default();
        let p9 = P9Thermal::new(15.0, 170.0);
        // Retained tile: high probability; omitted ecliptic pole: zero.
        assert!(detection_probability(&survey, &p9, 0.0, 0.0) > 0.5);
        assert_eq!(detection_probability(&survey, &p9, 270.0, 66.56), 0.0);
    }
}
