//! Film data from p9-2020-ism-forces; see its module documentation and headline tests.

use p9_2020_ism_forces::Scenario;
use p9_2020_ism_forces::reference::{CRITICAL_MASS_MAGNETIC_G, MASS_SNR3_DRAG_G};
use serde_json::{Value, json};
pub fn export() -> Value {
    let s = Scenario::fiducial();
    // Vary only speed; all other fiducial gas, field and flyby parameters stay fixed.
    let speeds: Vec<Value> = (0..=60).map(|k| {let beta = 10f64.powf(-4.0 + k as f64 / 30.0); let q = s.with_beta(beta); json!({"speed_c":beta,"drag_ratio":q.drag_to_gravity(),"magnetic_ratio":q.magnetic_to_gravity()})}).collect();
    json!({"force_curves":speeds,"probe_mass_g":s.mass_g,"planet_mass_earth":s.planet_mass_earth,"snr_threshold":3.0,"mass_g":s.mass_for_snr_drag(3.0),"published":MASS_SNR3_DRAG_G,"critical_magnetic_mass_g":s.critical_mass_magnetic(),"published_critical_magnetic_mass_g":CRITICAL_MASS_MAGNETIC_G,"drag_to_gravity":s.drag_to_gravity(),"magnetic_to_gravity":s.magnetic_to_gravity(),"speed_c":s.beta,"impact_au":s.impact_au,"scope":"fiducial closed-form force and noise scalings"})
}
