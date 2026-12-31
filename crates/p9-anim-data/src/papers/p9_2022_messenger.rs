//! Film data from p9-2022-messenger; see its module documentation and headline tests.

use crate::comparison::Comparison;
use p9_2022_messenger::{flight_time_years, isotropic_band_probability};
use serde_json::{Value, json};
pub fn export() -> Value {
    // Section 2 gives 60 km/s, 32/65 yr from 300/600 AU; Section 5 gives a 7 deg band.
    let t = flight_time_years(600.0, 60.0, 100_000);
    json!({"flight_years":t,"published":65.0,"flight_300au_years":flight_time_years(300.0,60.0,100_000),"published_300au_years":32.0,"band_probability":isotropic_band_probability(7.0),"comparison":Comparison::ContextOnly.evaluate(t,"radial model omits the paper's scattering"),"scope":"no radiant fit or Planet Nine association"})
}
