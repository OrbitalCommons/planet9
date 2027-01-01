//! Film data from p9-2013-iorio-new-horizons; see its module documentation and headline tests.
//!
//! The ledger shows the pinned-Sun peak-to-peak range signal of the Fig. A
//! geometry with f_X = 0, the largest of the six panels (the crate's test
//! `fig_a_reproduces_with_the_sun_pinned` holds all six curve endpoints to
//! 0.3 m), beside the paper's approximate "about 10 m". It is context, not
//! graded: it sits about 10% above a round figure, which only a 20% tolerance
//! would pass. The free-falling-Sun countermodel is exported beside it.

use crate::comparison::Comparison;
use p9_2013_iorio_new_horizons::published::{
    RANGE_ACCURACY_M, ROCK_ICE_DISTANCE_AU, ROCK_ICE_MASS_EARTH, SPAN_YEARS,
};
use p9_2013_iorio_new_horizons::{Perturber, SunModel, range_signal};
use p9_core::constants::EARTH_MASS_SOLAR;
use serde_json::{Value, json};
pub fn export() -> Value {
    let px = Perturber::fig_a(
        ROCK_ICE_MASS_EARTH * EARTH_MASS_SOLAR,
        ROCK_ICE_DISTANCE_AU,
        0.0,
    );
    let pinned = range_signal(&px, SunModel::Pinned, SPAN_YEARS);
    let free = range_signal(&px, SunModel::FreeFalling, SPAN_YEARS);
    json!({
        "pinned_amplitude_m": pinned.peak_to_peak_m(),
        "comparison": Comparison::ContextOnly.evaluate(
            pinned.peak_to_peak_m(),
            "about 10% above an approximate published figure",
        ),
        "free_amplitude_m": free.peak_to_peak_m(),
        // Section 2.1: peak-to-peak amplitudes "as large as about 10 m", the
        // same 10 m as the assumed range accuracy.
        "published": RANGE_ACCURACY_M,
        "mass_earth": ROCK_ICE_MASS_EARTH,
        "distance_au": ROCK_ICE_DISTANCE_AU,
        "span_years": SPAN_YEARS,
        "time_years": free.t_years,
        "free_range_m": free.delta_rho_m,
        "pinned_range_m": pinned.delta_rho_m,
        "scope": "Fig A f=0; pinned-Sun interpretation is inferred, not stated by the paper",
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn free_fall_and_pinned_curves_keep_their_distinct_meaning() {
        let d = export();
        let free = d["free_amplitude_m"].as_f64().unwrap();
        let pinned = d["pinned_amplitude_m"].as_f64().unwrap();
        assert!(pinned > 50.0 * free);
        assert_eq!(d["comparison"]["kind"], "context_only");
        assert!(d["comparison"]["within"].is_null());
        assert_eq!(
            d["time_years"].as_array().unwrap().len(),
            d["free_range_m"].as_array().unwrap().len()
        );
        assert_eq!(
            d["free_range_m"].as_array().unwrap().len(),
            d["pinned_range_m"].as_array().unwrap().len()
        );
    }
}
