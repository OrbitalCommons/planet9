//! Film data from p9-2020-ism-forces; see its module documentation and headline tests.

use p9_2020_ism_forces::Scenario;
use p9_2020_ism_forces::reference::{CRITICAL_MASS_MAGNETIC_G, MASS_SNR3_DRAG_G};
use serde_json::{Value, json};
pub fn export() -> Value {
    let s = Scenario::fiducial();
    json!({"mass_g":s.mass_for_snr_drag(3.0),"published":MASS_SNR3_DRAG_G,"critical_magnetic_mass_g":s.critical_mass_magnetic(),"published_critical_magnetic_mass_g":CRITICAL_MASS_MAGNETIC_G,"drag_to_gravity":s.drag_to_gravity(),"magnetic_to_gravity":s.magnetic_to_gravity(),"speed_c":s.beta,"impact_au":s.impact_au,"scope":"fiducial closed-form force and noise scalings"})
}
