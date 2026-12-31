//! Film data from p9-2015-periodic-extinctions; see its module documentation and headline tests.

use p9_2015_periodic_extinctions::{
    giant_quadrupole, node_crossing_interval_years, semimajor_axis_au,
};
use serde_json::{Value, json};
pub fn export() -> Value {
    // Section 3 cases and the 27 Myr crossing interval; Eqs 6-7 use 54 Myr precession.
    let rows:Vec<Value>=[(0.5,25.0,108.0),(0.5,35.0,100.0),(0.2,25.0,93.5),(0.1,25.0,91.6)].into_iter().map(|(e,i,p)|json!({"e":e,"inclination_deg":i,"a_au":semimajor_axis_au(54e6,e,i),"published_a_au":p})).collect();
    json!({"crossing_myr":node_crossing_interval_years(108.0,0.5,25.0)/1e6,"published":27.0,"quadrupole":giant_quadrupole(),"orbits":rows,"scope":"orbital precession only; no extinction evidence"})
}
