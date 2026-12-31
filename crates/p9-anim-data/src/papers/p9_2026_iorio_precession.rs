//! Fig. 4's four simultaneous precession constraints in explicit sky bands.
use p9_2026_iorio_precession::directional::{
    ERROR_INFLATION, FORMAL_ERRORS_MAS_CY, MASSES_EARTH, REGIONS, SaturnConstraints, scan_region,
};
use serde_json::{Value, json};

pub fn export() -> Value {
    let scans: Vec<_> = REGIONS.iter().map(|r| scan_region(*r, 0.125)).collect();
    let regions: Vec<Value> = scans
        .iter()
        .map(|scan| {
            let cases: Vec<Value> = MASSES_EARTH
                .iter()
                .enumerate()
                .map(|(i, m)| {
                    json!({
                        "mass_earth": m,
                        "minimum": scan.minimum(*m),
                        "distance_profile_au": scan.profile_au(*m),
                        "published_min_distance_au": scan.region.published_min_au[i],
                    })
                })
                .collect();
            json!({"name": scan.region.name, "ra_range_deg": scan.region.ra_deg,
               "dec_range_deg": scan.region.dec_deg, "ra_deg": scan.ra_deg,
               "grid_step_deg": scan.step_deg, "cases": cases})
        })
        .collect();
    let model = SaturnConstraints::default();
    let best = scans[0].minimum(MASSES_EARTH[0]);
    let distance_au: Vec<f64> = (0..=120).map(|i| 400.0 + i as f64 * 5.0).collect();
    let ratios: Vec<Vec<f64>> = (0..4)
        .map(|i| {
            distance_au
                .iter()
                .map(|r| {
                    model.rates_mas_cy(MASSES_EARTH[0], *r, best.ra_deg, best.dec_deg)[i].abs()
                        / (FORMAL_ERRORS_MAS_CY[i] * ERROR_INFLATION)
                })
                .collect()
        })
        .collect();
    json!({
        "method": "four fixed-direction Gauss rates; DE440 J2000 Saturn in ICRF",
        "scope": "Fig. 4 sky-band limits; no full ephemeris refit or Planet X/Y orbit search",
        "formal_errors_mas_cy": FORMAL_ERRORS_MAS_CY,
        "error_inflation": ERROR_INFLATION,
        "regions": regions,
        "ratio_test": {"mass_earth": MASSES_EARTH[0], "direction": best,
                       "distance_au": distance_au, "ratios": ratios,
                       "labels": ["eccentricity", "inclination", "orbital node", "perihelion"],
                       "limit_ratio": 1.0},
        "p9_light_min_distance_au": scans[0].minimum(MASSES_EARTH[0]).distance_au,
        "p9_heavy_min_distance_au": scans[0].minimum(MASSES_EARTH[1]).distance_au,
        // Paper §4 context only: distinct orbital searches not reproduced here.
        "published": {"planet_y_mercury_min_a_au": 125.0,
                      "planet_x_verdict": "ruled out in the paper's tested orbital range"},
    })
}
