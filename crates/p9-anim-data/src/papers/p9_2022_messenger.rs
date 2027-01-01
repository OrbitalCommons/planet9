//! Film data from p9-2022-messenger; see its module documentation and headline tests.

use crate::comparison::Comparison;
use p9_2022_messenger::{flight_time_years, isotropic_band_probability};
use serde_json::{Value, json};
pub fn export() -> Value {
    // Section 2 gives 60 km/s, 32/65 yr from 300/600 AU; Section 3 gives the 7 deg band (12%).
    let t = flight_time_years(600.0, 60.0, 100_000);
    // Radial two-body travel time for the Section 2 impact speed.
    let curve: Vec<Value> = (1..=60)
        .map(|k| {
            let r = k as f64 * 10.0;
            json!({"distance_au":r,"time_years":flight_time_years(r,60.0,10000)})
        })
        .collect();
    json!({"curve":curve,"speed_kms":60.0,"published_distances_au":[300.0,600.0],"flight_years":t,"published":65.0,"flight_300au_years":flight_time_years(300.0,60.0,100_000),"published_300au_years":32.0,"band_probability":isotropic_band_probability(7.0),"comparison":Comparison::ContextOnly.evaluate(t,"radial model omits the paper's scattering"),"scope":"no radiant fit or Planet Nine association"})
}
