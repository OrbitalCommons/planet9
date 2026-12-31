//! Film data from p9-2009-iorio-tidal; see its module documentation and headline tests.

use p9_2009_iorio_tidal::bounds::{Allowance, ecliptic_profile, min_distance_au};
use p9_2009_iorio_tidal::precession::{PerihelionResponse, direction};
use p9_2009_iorio_tidal::reference::{CANDIDATES, mars};
use serde_json::{Value, json};
use std::f64::consts::FRAC_PI_2;
pub fn export() -> Value {
    let r = PerihelionResponse::new(&mars());
    let a = Allowance::mars();
    let k = a.k_max(r.coefficient(&direction(0.0, FRAC_PI_2)));
    let rows:Vec<Value>=CANDIDATES.iter().map(|c|json!({"mass_label":c.label,"polar_au":min_distance_au(c.gm,k),"published_polar_au":c.z_axis_au,"ecliptic_au":ecliptic_profile(&r,&a,c.gm),"published_peak_au":c.upper_au})).collect();
    json!({"longitude_deg":(0..360).collect::<Vec<_>>(),"polar_earth_au":rows[1]["polar_au"],"published":CANDIDATES[1].z_axis_au,"masses":rows})
}
