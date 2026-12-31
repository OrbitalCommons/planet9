//! Film export for `p9-2021-act-mm`: the numbers its scene and ledger entry draw.

use p9_2021_act_mm::fortney::{MODELS, TABLE_DISTANCE_AU};
use p9_2021_act_mm::survey_model::{ActSurvey, NU_98_GHZ, NU_150_GHZ, NU_229_GHZ};
use serde_json::{Value, json};
use std::f64::consts::PI;

pub fn export() -> Value {
    let nominal = ActSurvey::default();
    let deepest = ActSurvey::deepest();
    let shallowest = ActSurvey::shallowest();

    let distances: Vec<f64> = (0..=90).map(|k| 200.0 + 10.0 * k as f64).collect();

    let cases: Vec<Value> = [MODELS[1], MODELS[4]]
        .iter()
        .enumerate()
        .map(|(i, c)| {
            // Naess et al. abstract: spatial search envelopes and population exclusions.
            let (reach_lo, reach_hi, eliminated) = [(325.0, 625.0, 0.17), (425.0, 775.0, 0.09)][i];
            let flux: Vec<f64> = distances
                .iter()
                .map(|&d| c.flux_mjy(d, NU_150_GHZ))
                .collect();
            json!({
                "mass_earth": c.mass_earth,
                "radius_earth": c.radius_earth,
                "temp_k": c.temperature_k,
                "flux_150_mjy_at_500au": c.flux_mjy(TABLE_DISTANCE_AU, NU_150_GHZ),
                "flux_by_band_mjy": [
                    c.flux_mjy(TABLE_DISTANCE_AU, NU_98_GHZ),
                    c.flux_mjy(TABLE_DISTANCE_AU, NU_150_GHZ),
                    c.flux_mjy(TABLE_DISTANCE_AU, NU_229_GHZ),
                ],
                "flux_150_mjy": flux,
                "reach_shallow_au": c.reach_au(&shallowest),
                "reach_nominal_au": c.reach_au(&nominal),
                "reach_deep_au": c.reach_au(&deepest),
                "published": {
                    "radius_earth": c.radius_earth,
                    "temp_k": c.temperature_k,
                    "flux_150_mjy_at_500au": c.published_flux_mjy[1],
                    "reach_lo_au": reach_lo,
                    "reach_hi_au": reach_hi,
                    "eliminated": eliminated,
                },
            })
        })
        .collect();

    let models: Vec<Value> = MODELS.iter().map(|c| json!({
        "mass_earth": c.mass_earth,
        "composition": c.composition,
        "radius_earth": c.radius_earth,
        "temperature_k": c.temperature_k,
        "flux_by_band_mjy": ([NU_98_GHZ, NU_150_GHZ, NU_229_GHZ].map(|nu| c.flux_mjy(TABLE_DISTANCE_AU, nu))),
        "published_flux_by_band_mjy": c.published_flux_mjy,
    })).collect();

    json!({
        "limit_lo_mjy": deepest.flux_limit_mjy,
        "limit_nominal_mjy": nominal.flux_limit_mjy,
        "limit_hi_mjy": shallowest.flux_limit_mjy,
        "area_deg2": nominal.area_deg2,
        "sky_fraction": nominal.area_sr() / (4.0 * PI),
        "table_distance_au": TABLE_DISTANCE_AU,
        "distance_au": distances,
        "cases": cases,
        "flux_5me_150_mjy": MODELS[1].flux_mjy(TABLE_DISTANCE_AU, NU_150_GHZ),
        "model": "Fortney Table 1 nominal composition; monochromatic Planck law",
        "reach_method": "uniform flux-limit crossing, not the spatial ACT search envelope",
        "models": models,
        "frequencies_ghz": [NU_98_GHZ / 1e9, NU_150_GHZ / 1e9, NU_229_GHZ / 1e9],
    })
}
