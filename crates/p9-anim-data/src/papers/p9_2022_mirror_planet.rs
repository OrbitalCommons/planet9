//! Film data from p9-2022-mirror-planet; see its module documentation and headline tests.

use p9_2022_mirror_planet::{envelope, magnitude_range};
use serde_json::{Value, json};
pub fn export() -> Value {
    let (bright, faint) = magnitude_range();
    let rows:Vec<Value>=[10.0,20.0,30.0,40.0,50.0].into_iter().map(|t|{let e=envelope(5.0,0.0001,t);json!({"temperature_k":t,"magnitude":e.magnitude,"optical_radius_m":e.optical_radius_m,"mirror_radius_m":e.mirror_radius_m})}).collect();
    // Figure 1 approximate bright/faint edges, as used by tests/headline.rs.
    json!({"curve_mass_earth":5.0,"curve_ordinary_fraction":0.0001,"bright_mag":bright,"faint_mag":faint,"published":26.5,"published_faint_mag":29.0,"temperature_curve":rows,"scope":"conditional isothermal envelope; curve fixes 5 Earth masses and ordinary fraction 0.0001"})
}
