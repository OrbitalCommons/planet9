//! Film data from p9-2022-solar-barycentre; see its module documentation and headline tests.

use p9_2022_solar_barycentre::{peak_period, series};
use serde_json::{Value, json};
pub fn export() -> Value {
    let with = series(true);
    let without = series(false);
    // series() documents 0.1-year samples from 1600, with the mean removed.
    // Section 3 / Fig 3: ~11.9 years with the proposed planet, ~19.8 without.
    json!({"period_years":peak_period(&with,8.0,35.0),"published":11.9,"without_period_years":peak_period(&without,8.0,35.0),"published_without_years":19.8,"time_years":(0..with.len()).map(|k|1600.0+k as f64*0.1).collect::<Vec<_>>(),"with_planet_mean_subtracted_solar_radii":with,"without_planet_mean_subtracted_solar_radii":without,"scope":"scalar Sun-barycentre distance, not a force spectrum or sunspot comparison"})
}
