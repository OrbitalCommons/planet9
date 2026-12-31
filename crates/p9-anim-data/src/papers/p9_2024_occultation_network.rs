//! Film data from p9-2024-occultation-network; see its module documentation and headline tests.

use p9_2024_occultation_network::dynamics::TIDE_DISTANCE_AU;
use p9_2024_occultation_network::fisher::{KboFloor, Nuisance, SkySummary};
use p9_2024_occultation_network::population::Population;
use p9_2024_occultation_network::reference::SIGMA_M_P90_FLOOR;
use p9_2024_occultation_network::survey::{Array, Survey};
use serde_json::{Value, json};
pub fn export() -> Value {
    let survey = Survey::full(Array::HEADLINE);
    let mba = survey.run(Population::MainBelt);
    let trojan = survey.run(Population::Trojan);
    let tidal = (mba.fisher + trojan.fisher).tidal(Nuisance::ALL);
    let map = tidal.sky_map(3000, Some(&KboFloor::published()));
    let s = SkySummary::of(&map);
    let mut uncertainties: Vec<f64> = map.iter().map(|(_, sigma)| *sigma).collect();
    uncertainties.sort_by(f64::total_cmp);
    let cdf:Vec<Value>=uncertainties.iter().enumerate().map(|(i,sigma)|json!({"sky_fraction":(i+1) as f64/uncertainties.len() as f64,"mass_sigma_earth":sigma})).collect();
    json!({"sky_cdf":cdf,"mass_uncertainties_earth":uncertainties,"mass_percentile":0.9,"reference_distance_au":TIDE_DISTANCE_AU,"mass_sigma_p90":s.p90,"published":SIGMA_M_P90_FLOOR,"minimum_mass_sigma":s.min,"fraction_detected":s.fraction_detected,"hourly_rate_quantiles":[0.1,0.5,0.9],"main_belt_events_per_clear_hour":mba.hourly_rate,"trojan_events_per_clear_hour":trojan.hourly_rate,"scope":"full synthetic survey, adopted nuisances and published KBO floor; event rate misses"})
}
