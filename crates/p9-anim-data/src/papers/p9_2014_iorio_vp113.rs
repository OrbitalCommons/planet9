//! Film data from p9-2014-iorio-vp113; see its module documentation and headline tests.

use crate::comparison::Comparison;
use p9_2014_iorio_vp113::published::{D_07_AU, REFERENCE_MASS_EARTH};
use p9_2014_iorio_vp113::{Constraint, ecliptic_scan};
use serde_json::{Value, json};
pub fn export() -> Value {
    let cs = [Constraint::mars(), Constraint::saturn()];
    let s = ecliptic_scan(&cs, REFERENCE_MASS_EARTH, 0.0);
    json!({"minimum_au":s.min_au,"median_au":s.median_au,"maximum_au":s.max_au,"min_longitude_deg":s.min_lambda_deg,"fraction_above_published_floor":s.fraction_above_published_floor,"mass_earth":REFERENCE_MASS_EARTH,"published":D_07_AU.0,"published_range_au":[D_07_AU.0,D_07_AU.1],"comparison":Comparison::Range{lower:D_07_AU.0,upper:D_07_AU.1}.evaluate(s.min_au,"weakest direction falls below the paper's range")})
}
