//! Film export for `p9-2025-russell-albedo`: the numbers its scene and ledger entry draw.

use p9_2025_russell_albedo::albedo::{giant_power_law, uranus_neptune_mean};
use p9_2025_russell_albedo::composition::{Composition, LARGE_COLD, SMALL_WARM};
use p9_2025_russell_albedo::photometry::{
    APHELION_AU, absolute_h, apparent_v, apparent_v_aphelion,
};
use p9_2025_russell_albedo::{
    PUBLISHED_ALBEDO_MAX, PUBLISHED_ALBEDO_MIN, PUBLISHED_ALBEDO_POWER_LAW,
    PUBLISHED_APPARENT_BRIGHT, PUBLISHED_APPARENT_FAINT, PUBLISHED_ENVELOPE_FRAC_MAX,
    PUBLISHED_ENVELOPE_FRAC_MIN, PUBLISHED_H_BRIGHT, PUBLISHED_H_FAINT, PUBLISHED_MASS_EARTH,
    PUBLISHED_MASS_MINUS, PUBLISHED_MASS_PLUS, PUBLISHED_POWER_LAW_FIT, PUBLISHED_RADIUS_MAX_EARTH,
    PUBLISHED_RADIUS_MIN_EARTH,
};
use p9_core::analysis::photometry::{
    ALBEDO_NEPTUNE, absolute_magnitude, apparent_magnitude, mass_radius_neptunian, opposition_delta,
};
use p9_core::analysis::surveys::limiting_magnitude;
use p9_core::constants::{AU_KM, EARTH_RADIUS_KM, PC_AU};
use serde_json::{Value, json};

/// Angular diameter (arcsec) of a body of `radius_earth` seen from `distance_au`.
fn angular_diameter_arcsec(radius_earth: f64, distance_au: f64) -> f64 {
    2.0 * radius_earth * EARTH_RADIUS_KM / (distance_au * AU_KM) * PC_AU
}

fn endpoint(name: &str, comp: &Composition, distances: &[f64]) -> Value {
    json!({
        "name": name,
        "radius_earth": comp.radius_earth,
        "albedo": comp.albedo,
        "envelope_fraction": comp.envelope_fraction,
        "h": absolute_h(comp),
        "v": apparent_v_aphelion(comp),
        "v_curve": distances.iter().map(|&d| apparent_v(comp, d)).collect::<Vec<_>>(),
        "disk_arcsec": angular_diameter_arcsec(comp.radius_earth, APHELION_AU),
    })
}

pub fn export() -> Value {
    let distances: Vec<f64> = (0..=70).map(|k| 300.0 + 10.0 * k as f64).collect();

    // The assumption the survey papers used before: a scaled-down Neptune.
    let neptune_radius = mass_radius_neptunian(PUBLISHED_MASS_EARTH);
    let neptune_h = absolute_magnitude(neptune_radius * EARTH_RADIUS_KM, ALBEDO_NEPTUNE);
    let neptune_v = |d: f64| apparent_magnitude(neptune_h, d, opposition_delta(d));

    let bright = endpoint("larger, colder, more reflective", &LARGE_COLD, &distances);
    let faint = endpoint("smaller, warmer, darker", &SMALL_WARM, &distances);

    // Sect. 5b: power law through the giant planets' V albedos (Mallama et
    // al.), extrapolated to the aphelion. The ledger's number, shown as
    // context: it re-runs the paper's own fit on the same inputs.
    let fit = giant_power_law();

    json!({
        "distance_au": distances,
        "aphelion_au": APHELION_AU,
        "bright": bright,
        "faint": faint,
        "h_bright": absolute_h(&LARGE_COLD),
        "h_faint": absolute_h(&SMALL_WARM),
        "v_bright": apparent_v_aphelion(&LARGE_COLD),
        "v_faint": apparent_v_aphelion(&SMALL_WARM),
        "albedo_power_law_aphelion": fit.at(APHELION_AU),
        "albedo_power_law_fit": [fit.coeff, fit.exponent, fit.r_squared],
        "albedo_uranus_neptune": uranus_neptune_mean(),
        "scaled_neptune": {
            "mass_earth": PUBLISHED_MASS_EARTH,
            "radius_earth": neptune_radius,
            "albedo": ALBEDO_NEPTUNE,
            "h": neptune_h,
            "v": neptune_v(APHELION_AU),
            "v_curve": distances.iter().map(|&d| neptune_v(d)).collect::<Vec<_>>(),
        },
        "depths": {
            "ps1": limiting_magnitude("PS1 3pi"),
            "des": limiting_magnitude("DES"),
        },
        "published": {
            "mass_earth": PUBLISHED_MASS_EARTH,
            "mass_plus": PUBLISHED_MASS_PLUS,
            "mass_minus": PUBLISHED_MASS_MINUS,
            "radius_earth": [PUBLISHED_RADIUS_MIN_EARTH, PUBLISHED_RADIUS_MAX_EARTH],
            "envelope_fraction": [PUBLISHED_ENVELOPE_FRAC_MIN, PUBLISHED_ENVELOPE_FRAC_MAX],
            "albedo": [PUBLISHED_ALBEDO_MIN, PUBLISHED_ALBEDO_MAX],
            "albedo_power_law": PUBLISHED_ALBEDO_POWER_LAW,
            "albedo_power_law_fit": PUBLISHED_POWER_LAW_FIT,
            "h": [PUBLISHED_H_BRIGHT, PUBLISHED_H_FAINT],
            "v": [PUBLISHED_APPARENT_BRIGHT, PUBLISHED_APPARENT_FAINT],
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn power_law_albedo_is_exported_at_the_aphelion() {
        let v = export();
        let a9 = v["albedo_power_law_aphelion"].as_f64().unwrap();
        assert!(
            (a9 / PUBLISHED_ALBEDO_POWER_LAW - 1.0).abs() < 0.05,
            "A9 = {a9}"
        );
        assert_eq!(v["aphelion_au"].as_f64().unwrap(), 630.0);
        assert!((v["albedo_uranus_neptune"].as_f64().unwrap() - 0.465).abs() < 1e-12);
    }
}
