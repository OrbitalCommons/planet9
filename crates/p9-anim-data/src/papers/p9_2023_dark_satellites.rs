//! Film data from p9-2023-dark-satellites; see its module documentation and headline tests.

use p9_2023_dark_satellites::reference::{ALMA_LIMIT_JY, FLUX_300GHZ_JY, PLANET_NINE, SATELLITE};
use p9_2023_dark_satellites::tides::detection_threshold_hz;
use serde_json::{Value, json};
pub fn export() -> Value {
    let curve: Vec<Value> = (1..=30)
        .map(|k| {
            let nu = k as f64 * 10e9;
            json!({"frequency_ghz":nu/1e9,"flux_jy":SATELLITE.flux_jy(&PLANET_NINE,nu)})
        })
        .collect();
    json!({"published_alma_limit_jy":ALMA_LIMIT_JY,"flux_jy":SATELLITE.flux_jy(&PLANET_NINE,300e9),"published":FLUX_300GHZ_JY,"temperature_k":SATELLITE.temperature(&PLANET_NINE),"spectrum":curve,"detection_threshold_hz":detection_threshold_hz(&SATELLITE,&PLANET_NINE,ALMA_LIMIT_JY,100e9,300e9),"scope":"fiducial conditional satellite, not a sky search"})
}
