//! Film data from p9-2023-axion-star; see its module documentation and headline tests.

use p9_2023_axion_star::{
    decay_photon_hz, maximum_mass_solar, minimum_radius_km, planet_mass_solution,
    qcd_abundance_solution,
};
use serde_json::{Value, json};
pub fn export() -> Value {
    let (m, f) = planet_mass_solution(5.0);
    let (qm, qf) = qcd_abundance_solution();
    // Section IV: ALP radius 6.14e4 km for the five-Earth-mass solution.
    json!({"radius_km":minimum_radius_km(m,f),"published":6.14e4,"particle_mass_ev":m,"decay_constant_gev":f,"photon_hz":decay_photon_hz(m),"qcd_max_mass_solar":maximum_mass_solar(qm,qf),"scope":"conditional particle model, not evidence for a planet"})
}
