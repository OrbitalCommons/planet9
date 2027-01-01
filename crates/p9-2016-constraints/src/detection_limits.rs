//! Brightness and native-band survey limits from Brown & Batygin (2016), Sections IV–V.
//!
//! Predicts Planet Nine's apparent brightness and maps which regions of
//! its orbit have been surveyed to sufficient depth.
//!
//! TODO: Full sky coverage analysis requires survey footprint data from
//! starfield-datasources (WISE, CRTS, Pan-STARRS, DES).

use std::f64::consts::PI;

use p9_core::analysis::photometry;
use p9_core::constants::EARTH_RADIUS_KM;
use p9_core::types::P9Params;
use p9_core::units::{km, Length};

/// Predict V-band apparent magnitude of Planet Nine at a given true anomaly,
/// using the shared p9-core photometry (H from diameter and albedo, then the
/// reflected-sunlight m = H + 5 log10(r·Δ) law with Δ at opposition; the
/// phase function is ≈ 1 near opposition at these distances).
pub fn predicted_v_magnitude(p9: &P9Params, true_anomaly: f64, albedo: f64, radius_km: f64) -> f64 {
    let r = p9.a * (1.0 - p9.e * p9.e) / (1.0 + p9.e * true_anomaly.cos());
    let h = photometry::absolute_magnitude(radius_km, albedo);
    photometry::apparent_magnitude(h, r, photometry::opposition_delta(r))
}

/// Section IV's approximate Fortney relation, extended by the paper to 20 M⊕.
/// Source: https://arxiv.org/html/1603.05712v2, Section IV.
/// This paper-specific physical prior is not the modern Neptune scaling.
pub fn estimate_radius(mass_earth: f64) -> Length {
    km((2.4 + 0.1 * mass_earth) * EARTH_RADIUS_KM)
}

/// Compute the sky position (ecliptic longitude, latitude) of Planet Nine
/// at a given true anomaly.
///
/// Returns (lambda, beta) in radians.
pub fn sky_position(p9: &P9Params, true_anomaly: f64) -> (f64, f64) {
    let r = p9.a * (1.0 - p9.e * p9.e) / (1.0 + p9.e * true_anomaly.cos());

    // Position in orbital plane
    let x_orb = r * true_anomaly.cos();
    let y_orb = r * true_anomaly.sin();

    // Rotate to ecliptic
    let cos_w = p9.omega.cos();
    let sin_w = p9.omega.sin();
    let cos_i = p9.i.cos();
    let sin_i = p9.i.sin();
    let cos_o = p9.omega_big.cos();
    let sin_o = p9.omega_big.sin();

    let x = (cos_o * cos_w - sin_o * sin_w * cos_i) * x_orb
        + (-cos_o * sin_w - sin_o * cos_w * cos_i) * y_orb;
    let y = (sin_o * cos_w + cos_o * sin_w * cos_i) * x_orb
        + (-sin_o * sin_w + cos_o * cos_w * cos_i) * y_orb;
    let z = sin_w * sin_i * x_orb + cos_w * sin_i * y_orb;

    let dist = (x * x + y * y + z * z).sqrt();
    let lambda = y.atan2(x);
    let beta = (z / dist).asin();

    (lambda, beta)
}

/// Brightness curve: V magnitude vs true anomaly for the full orbit.
pub fn brightness_curve(p9: &P9Params, albedo: f64, n_points: usize) -> Vec<(f64, f64, f64)> {
    let radius_km = (estimate_radius(p9.mass_earth) / km(1.0)).value;

    (0..n_points)
        .map(|i| {
            let nu = (i as f64 / n_points as f64) * 2.0 * PI - PI;
            let v_mag = predicted_v_magnitude(p9, nu, albedo, radius_km);
            let r = p9.a * (1.0 - p9.e * p9.e) / (1.0 + p9.e * nu.cos());
            (nu, r, v_mag)
        })
        .collect()
}

/// A printed survey limit in its native passband. No implicit colour conversion.
#[derive(Clone, Copy, Debug, serde::Serialize)]
pub struct SurveyDepth {
    pub name: &'static str,
    pub band: &'static str,
    pub depth: f64,
    pub selection: &'static str,
}

/// Brown & Batygin (2016), Sections V.2–V.4. WISE is deliberately absent:
/// Section V.1 says its thermal/IR limit supplies no Planet Nine constraint.
pub fn survey_depths() -> Vec<SurveyDepth> {
    vec![
        SurveyDepth {
            name: "CRTS north",
            band: "V",
            depth: 19.1,
            selection: "historical northern fields",
        },
        SurveyDepth {
            name: "CRTS south",
            band: "V",
            depth: 18.6,
            selection: "historical southern fields",
        },
        SurveyDepth {
            name: "PS1 transient",
            band: "g",
            depth: 21.0,
            selection: "declination > -30 deg; outside Galactic plane",
        },
        SurveyDepth {
            name: "PS1 moving",
            band: "r",
            depth: 22.5,
            selection: "current analysis limited to 600 AU",
        },
        SurveyDepth {
            name: "DES planned",
            band: "r",
            depth: 23.8,
            selection: "planned 2018 depth, partial footprint",
        },
    ]
}

/// Fraction of true-anomaly angle brighter than a hypothetical V limit.
/// Not a time fraction, footprint integral, or actual detection probability.
pub fn detectable_fraction(p9: &P9Params, v_limit: f64, albedo: f64) -> f64 {
    let n = 1000;
    let radius_km = (estimate_radius(p9.mass_earth) / km(1.0)).value;
    let n_detectable = (0..n)
        .filter(|&i| {
            let nu = (i as f64 / n as f64) * 2.0 * PI - PI;
            predicted_v_magnitude(p9, nu, albedo, radius_km) < v_limit
        })
        .count();

    n_detectable as f64 / n as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn native_bands_cannot_be_silently_used_as_v_limits() {
        let rows = survey_depths();
        assert!(!rows.iter().any(|r| r.name.contains("WISE")));
        assert_eq!(rows.iter().filter(|r| r.band == "V").count(), 2);
        assert!(rows
            .iter()
            .filter(|r| r.name.starts_with("PS1"))
            .all(|r| r.band != "V"));
    }

    #[test]
    fn test_brightness_at_perihelion_vs_aphelion() {
        let p9 = P9Params::nominal_2016();

        let radius_km = (estimate_radius(p9.mass_earth) / km(1.0)).value;
        let v_peri = predicted_v_magnitude(&p9, 0.0, 0.5, radius_km);
        let v_apo = predicted_v_magnitude(&p9, PI, 0.5, radius_km);

        // Should be much brighter at perihelion
        assert!(
            v_peri < v_apo,
            "Perihelion V={:.1} should be < aphelion V={:.1}",
            v_peri,
            v_apo
        );

        // Paper predicts V ~ 22-25 for nominal parameters
        assert!(
            v_peri > 15.0 && v_peri < 30.0,
            "Perihelion V={:.1} out of expected range",
            v_peri
        );
    }

    #[test]
    fn test_estimate_radius_typed_matches_km() {
        use approx::assert_relative_eq;
        for &m in &[1.0, 10.0, 20.0] {
            assert_relative_eq!(
                (estimate_radius(m) / km(1.0)).value,
                (2.4 + 0.1 * m) * EARTH_RADIUS_KM,
                max_relative = 1e-12
            );
        }
    }

    #[test]
    fn test_radius_estimate() {
        let r_10 = (estimate_radius(10.0) / km(1.0)).value;
        let r_1 = (estimate_radius(1.0) / km(1.0)).value;

        // 10 Earth mass should have larger radius than 1 Earth mass
        assert!(r_10 > r_1);
        // Should be in Neptune-size range (20,000-30,000 km) for 10 M_Earth
        assert!(
            r_10 > 15_000.0 && r_10 < 40_000.0,
            "R(10 M_Earth) = {:.0} km",
            r_10
        );
    }

    #[test]
    fn test_sky_position_coplanar() {
        let mut p9 = P9Params::nominal_2016();
        p9.i = 0.0;
        p9.omega = 0.0;
        p9.omega_big = 0.0;

        let (_lambda, beta) = sky_position(&p9, 0.0);
        // Coplanar at perihelion with ω=Ω=0 should be on ecliptic
        assert!(
            beta.abs() < 0.01,
            "β should be ~0 for coplanar: {:.4}",
            beta
        );
    }

    #[test]
    fn test_brightness_curve_monotonic_near_perihelion() {
        let p9 = P9Params::nominal_2016();
        let curve = brightness_curve(&p9, 0.5, 100);

        assert_eq!(curve.len(), 100);

        // Find brightest point (lowest V)
        let brightest = curve
            .iter()
            .min_by(|a, b| a.2.partial_cmp(&b.2).unwrap())
            .unwrap();
        // Should be near perihelion (ν ≈ 0)
        assert!(
            brightest.0.abs() < 0.5,
            "Brightest at ν={:.2} rad, expected near 0",
            brightest.0
        );
    }
}
