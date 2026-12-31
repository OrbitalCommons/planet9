//! Film data from p9-2020-solar-sail-precursor; see its module documentation and headline tests.

use p9_2020_solar_sail_precursor::reference::ABSTRACT_PLUTO_YR;
use p9_2020_solar_sail_precursor::{A_PLUTO_AU, Sail, critical_surface_density};
use p9_core::constants::YEAR_DAYS;
use serde_json::{Value, json};
pub fn export() -> Value {
    // Abstract / Fig 1: 0.5 mm shell released at rest at 1 AU.
    let sail = Sail::hollow_sphere(0.0005);
    let rows: Vec<Value> = (0..=40)
        .map(|k| {
            let r = 1.0 + k as f64;
            json!({"distance_au":r,"time_years":sail.travel_time_days(1.0,r)/YEAR_DAYS})
        })
        .collect();
    json!({"pluto_distance_au":A_PLUTO_AU,"pluto_years":sail.travel_time_days(1.0,A_PLUTO_AU)/YEAR_DAYS,"published":ABSTRACT_PLUTO_YR,"shell_m":0.0005,"critical_surface_density_kg_m2":critical_surface_density(),"trajectory":rows,"scope":"radial release at rest, no launch or payload model"})
}
