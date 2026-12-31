//! Film data from p9-2020-hierarchical-triples; see its module documentation and headline tests.

use p9_2020_hierarchical_triples::critical::{C_CRIT, critical_mass_eqn16};
use p9_2020_hierarchical_triples::emax::emax_double_averaged;
use p9_2020_hierarchical_triples::{
    FIG7_DA_EMAX, I0_FIG3_DEG, I0_FIG7_DEG, PUBLISHED_LOG_MCRIT_ALPHA_0_5,
};
use serde_json::{Value, json};
pub fn export() -> Value {
    let rows:Vec<Value>=FIG7_DA_EMAX.iter().map(|&(a,p)|json!({"alpha":a,"emax":emax_double_averaged(a,I0_FIG7_DEG.to_radians()),"published":p})).collect();
    json!({"reference_inclination_deg":I0_FIG7_DEG,"emax":rows[4]["emax"],"published":FIG7_DA_EMAX[4].1,"eccentricity_curve":rows,"critical_mass_alpha_0_5":critical_mass_eqn16(0.5,I0_FIG3_DEG.to_radians(),C_CRIT),"published_nbody_critical_mass_alpha_0_5":10f64.powf(PUBLISHED_LOG_MCRIT_ALPHA_0_5),"scope":"circular perturber, double averaging; N-body resonance threshold is a different calculation"})
}
