use p9_core::coords::sky::ecliptic_vec_to_equatorial_deg;
use p9_core::data::ephemeris_constraint::brown_batygin_orbit;
use p9_core::types::position_at_true_anomaly;
use p9_space_strategy::report::build;
use p9_survey::ephemeris::{favored_arc, favored_interval_deg, nu_sigma_deg};
use p9_survey::refine::RUBIN_DEC_MAX_DEG;
use serde_json::{Value, json};

pub fn export() -> Value {
    let orbit = brown_batygin_orbit();
    let arc = favored_arc(&orbit, 160);
    let track: Vec<[f64; 2]> = (0..=720)
        .map(|k| {
            let position = position_at_true_anomaly(&orbit, (k as f64 / 2.0).to_radians()).position;
            let (ra, dec) = ecliptic_vec_to_equatorial_deg(&position);
            [ra, dec]
        })
        .collect();
    let lo = arc.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min);
    let hi = arc.iter().map(|p| p[1]).fold(f64::NEG_INFINITY, f64::max);
    let arc_south =
        arc.iter().filter(|p| p[1] <= RUBIN_DEC_MAX_DEG).count() as f64 / arc.len() as f64;
    // Use the same reference campaign that the finale draws. This policy also
    // searches crowded Galactic fields; it is not a hard northern-only cut.
    let strategy = build();
    let total_hours: f64 = strategy.tiles.iter().map(|t| t.hours).sum();
    let north_hours: f64 = strategy
        .tiles
        .iter()
        .filter(|t| t.dec_deg > RUBIN_DEC_MAX_DEG)
        .map(|t| t.hours)
        .sum();
    let planned: Vec<Value> = strategy
        .tiles
        .iter()
        .filter(|t| t.hours > 0.0)
        .map(|t| json!({"ra_deg":t.ra_deg,"dec_deg":t.dec_deg,"hours":t.hours}))
        .collect();
    json!({"arc":arc,"track":track,"dec_min":lo,"dec_max":hi,
        "rubin_dec_max":RUBIN_DEC_MAX_DEG,"arc_south_fraction":arc_south,
        "strategy_north_fraction":north_hours/total_hours,"strategy_hours":total_hours,
        "planned":planned,"favored_nu_deg":favored_interval_deg(),"nu_padding_deg":nu_sigma_deg(),
        "orbit":"Brown & Batygin (2016) reference orbit",
        "citation":"Fienga et al. (2016) phase prior; p9-survey::refine"})
}
