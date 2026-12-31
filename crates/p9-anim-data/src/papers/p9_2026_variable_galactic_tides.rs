//! Film data from p9-2026-variable-galactic-tides; see its module documentation and headline tests.

use crate::comparison::Comparison;
use p9_2026_variable_galactic_tides::full_model::{archived, rotate, summarize};
use serde_json::{Value, json};
pub fn export() -> Value {
    let r = archived();
    let s = summarize(&r.nominal, r.time_unit_myr);
    let conversion = (r.time_unit_myr * 1e6).powi(2);
    let curve:Vec<Value>=r.nominal.times_myr.iter().zip(&r.nominal.positions_kpc).zip(&r.nominal.hessian).map(|((&t,&p),&h)|{let g=rotate(p,h);json!({"time_myr":t,"g_per_year2":[g[(0,0)]/conversion,g[(1,1)]/conversion,g[(2,2)]/conversion,g[(0,1)]/conversion,g[(0,2)]/conversion,g[(1,2)]/conversion]})}).collect();
    // Abstract ~10 refers to the ensemble scale, not an exact nominal-orbit prediction.
    json!({"variation":s.variation,"published":10.0,"ratios_max":s.ratios,"density_solar":r.density_solar,"curve":curve,"archived":{"rerun":false,"agama_commit":r.agama_commit},"comparison":Comparison::ContextOnly.evaluate(s.variation,"nominal orbit versus an ensemble-scale statement"),"scope":"tensor rotations recomputed from archived full AGAMA fields"})
}
