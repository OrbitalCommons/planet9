//! Film data from p9-2026-variable-galactic-tides; see its module documentation and headline tests.
//!
//! `variation` is G3 max/min along our own integration of the nominal orbit.
//! `published` is the same statistic of the authors' tabulated nominal series
//! (Zenodo doi:10.5281/zenodo.20933813, CC-BY-4.0). The abstract's "order of
//! magnitude" is the spread over the paper's million-orbit ensemble; our
//! 1000-draw ensemble is exported beside it and is not graded.

use p9_2026_variable_galactic_tides::full_model::{
    archived, pool, summarize, summarize_tides, tides_per_gyr2,
};
use p9_2026_variable_galactic_tides::published::{
    ATTRIBUTION, SOURCE_LICENCE, SOURCE_URL, nominal,
};
use p9_2026_variable_galactic_tides::series_comparison::compare_orbit;
use serde_json::{Value, json};

/// Gyr^-2 to yr^-2.
const PER_YEAR2: f64 = 1e-18;

pub fn export() -> Value {
    let r = archived();
    let series = nominal();
    let ours = summarize(&r.nominal, r.time_unit_myr);
    let theirs = summarize_tides(&series.tides_per_gyr2);
    let difference = compare_orbit(&r.nominal, r.time_unit_myr, r.agama_g, &series);
    let curve: Vec<Value> = r
        .nominal
        .times_myr
        .iter()
        .zip(tides_per_gyr2(&r.nominal, r.time_unit_myr))
        .map(
            |(&time_myr, g)| json!({"time_myr": time_myr, "g_per_year2": g.map(|x| x * PER_YEAR2)}),
        )
        .collect();
    // Every tenth row of the authors' vertical tide, for the overlay.
    let published_curve: Vec<Value> = series
        .times_gyr
        .iter()
        .zip(&series.tides_per_gyr2)
        .step_by(10)
        .map(|(&time_gyr, g)| json!({"time_myr": time_gyr * 1000.0, "g3_per_year2": g[2] * PER_YEAR2}))
        .collect();
    let ensemble = pool(&r.ensemble, r.time_unit_myr);
    json!({
        "variation": ours.variation,
        "published": theirs.variation,
        "g3_range_per_year2": ours.g3_range_per_year2,
        "published_g3_range_per_year2": theirs.g3_range_per_year2,
        "ratios_max": ours.ratios,
        "published_ratios_max": theirs.ratios,
        "density_solar": r.density_solar,
        "published_density_solar": series.density_msun_pc3[0],
        "curve": curve,
        "published_curve": published_curve,
        "series_difference": {
            "g3_rms_fraction": difference.field.tides[2].rms,
            "g3_max_fraction": difference.field.tides[2].max,
            "radius_rms_pc": difference.trajectory.radius_rms_pc,
            "height_rms_pc": difference.trajectory.height_rms_pc,
            "vertical_drift_myr": difference.trajectory.vertical_drift_myr,
        },
        "ensemble": {
            "draws": ensemble.draws,
            "g3_range_per_year2": ensemble.g3_range_per_year2,
            "variation": ensemble.g3_range_per_year2[1] / ensemble.g3_range_per_year2[0],
            "density_range": ensemble.density_range,
            "published_density_range": [0.03, 0.20],
            "published_draws": 1_000_000,
        },
        "source": {"attribution": ATTRIBUTION, "url": SOURCE_URL, "licence": SOURCE_LICENCE},
        "archived": {"rerun": false, "agama_commit": r.agama_commit},
        "scope": "tensor rotations and series comparison recomputed from archived full-model fields",
    })
}
