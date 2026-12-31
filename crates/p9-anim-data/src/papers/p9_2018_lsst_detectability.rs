//! Film data from p9-2018-lsst-detectability; see its module documentation and headline tests.

use crate::comparison::Comparison;
use p9_2018_lsst_detectability::{
    circular_reach_au, rectangle_detectable_fraction, reference_selection,
};
use serde_json::{Value, json};
pub fn export() -> Value {
    // Same sample, seed and r-band depth as the crate executable; later BB21 model.
    let (sky, found) = reference_selection(100_000, 2018, 24.5);
    json!({"detected_fraction":found,"footprint_fraction":sky,"sample_size":100_000,"depth_mag":24.5,"perihelion_rectangle_fraction":rectangle_detectable_fraction(150.0,350.0,24.5,500),"aphelion_rectangle_fraction":rectangle_detectable_fraction(600.0,1600.0,24.5,500),"circular_nightly_reach_au":circular_reach_au(1.0,0.5),"published":0.61,"comparison":Comparison::ContextOnly.evaluate(found,"different orbit population and footprint"),"scope":"later BB21 population, not a minion_1016 rerun; published 61% is Section 2.1 sky coverage"})
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn later_population_is_not_scored_against_full_sky_coverage() {
        let d = export();
        assert_eq!(d["comparison"]["kind"], "context_only");
        assert!(d["comparison"]["within"].is_null());
        let found = d["detected_fraction"].as_f64().unwrap();
        let footprint = d["footprint_fraction"].as_f64().unwrap();
        assert!(found > 0.0 && found <= footprint && footprint <= 1.0);
    }
}
