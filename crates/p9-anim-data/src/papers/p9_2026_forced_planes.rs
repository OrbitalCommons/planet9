//! Film data from p9-2026-forced-planes; see its module documentation and headline tests.

use p9_2026_forced_planes::PUBLISHED_PLANES;
use p9_2026_forced_planes::laplace::{
    SecularSystem, invariable_pole, neptune_pole, pole_from_qp, resonance_a,
};
use p9_core::analysis::poles::{pole_separation_deg, pole_vector};
use serde_json::{Value, json};
pub fn export() -> Value {
    let sys = SecularSystem::giant_planets();
    let rows:Vec<Value>=PUBLISHED_PLANES.iter().map(|p|{let a=resonance_a(&sys,p.resonance.0,p.resonance.1);let (q,r)=sys.laplace_qp(a);let pole=pole_vector(p.i_deg.to_radians(),p.node_deg.to_radians());json!({"group":p.label,"a_au":a,"laplace_deg":pole_separation_deg(pole,pole_from_qp(q,r)),"invariable_deg":pole_separation_deg(pole,invariable_pole()),"neptune_deg":pole_separation_deg(pole,neptune_pole()),"published_laplace_deg":p.sep_laplace})}).collect();
    json!({"laplace_separation_deg":rows[0]["laplace_deg"],"published":PUBLISHED_PLANES[0].sep_laplace,"groups":rows,"nu18_au":sys.secular_resonance_a(sys.neptune_mode(),35.0,45.0),"scope":"computed reference planes; measured mean planes are published inputs"})
}
