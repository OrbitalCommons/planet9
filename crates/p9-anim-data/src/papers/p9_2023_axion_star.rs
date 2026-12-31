//! Film data from p9-2023-axion-star; see its module documentation and headline tests.

use p9_2023_axion_star::{
    abundance_fa_gev, decay_photon_hz, maximum_mass_solar, minimum_radius_km, planet_mass_solution,
    qcd_abundance_solution,
};
use p9_core::constants::EARTH_MASS_SOLAR;
use serde_json::{Value, json};
pub fn export() -> Value {
    let (m, f) = planet_mass_solution(5.0);
    let (qm, qf) = qcd_abundance_solution();
    // Conditional five-Earth-mass solutions around the abundance intersection.
    let curve:Vec<Value>=(0..=60).map(|k| {let mass=10f64.powf(-11.0+k as f64/20.0);let fa=abundance_fa_gev(mass);json!({"particle_mass_ev":mass,"maximum_mass_earth":maximum_mass_solar(mass,fa)/EARTH_MASS_SOLAR})}).collect();
    // Section IV: ALP radius 6.14e4 km for the five-Earth-mass solution.
    json!({"mass_curve":curve,"target_mass_earth":5.0,"radius_km":minimum_radius_km(m,f),"published":6.14e4,"particle_mass_ev":m,"decay_constant_gev":f,"photon_hz":decay_photon_hz(m),"qcd_max_mass_solar":maximum_mass_solar(qm,qf),"scope":"conditional particle model, not evidence for a planet"})
}
