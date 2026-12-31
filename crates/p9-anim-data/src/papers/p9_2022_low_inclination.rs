//! Film data from p9-2022-low-inclination; see its module documentation and headline tests.

use crate::comparison::Comparison;
use p9_2022_low_inclination::orbit::{nominal_elements, perihelion_au};
use p9_2022_low_inclination::secular::{
    ecliptic_inclination_range, inclination_to_pole, invariable_pole, quadrupole_nodal_period_yr,
};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use serde_json::{Value, json};
pub fn export() -> Value {
    let e = nominal_elements();
    let bodies = giant_planets_j2000();
    let pole = invariable_pole(&bodies);
    let i = inclination_to_pole(&e, &pole);
    let (lo, hi) = ecliptic_inclination_range(i, pole.z.acos());
    let t = quadrupole_nodal_period_yr(&e, &bodies, i) / 1e6;
    // Analytic precession cone: start at the maximum ecliptic tilt.
    let curve: Vec<Value> = (0..=120)
        .map(|k| {
            let phase = std::f64::consts::TAU * k as f64 / 120.0;
            let tilt = (i.cos() * pole.z - i.sin() * (1.0 - pole.z * pole.z).sqrt() * phase.cos())
                .clamp(-1.0, 1.0)
                .acos()
                .to_degrees();
            json!({"time_myr":t*k as f64/120.0,"inclination_deg":tilt})
        })
        .collect();
    // Section 3's ~100 Myr is an N-body estimate, not a quadrupole calculation.
    json!({"precession_curve":curve,"period_myr":t,"published":100.0,"inclination_range_deg":[lo.to_degrees(),hi.to_degrees()],"perihelion_au":perihelion_au(&e),"comparison":Comparison::ContextOnly.evaluate(t,"quadrupole clock, not the paper's N-body run"),"scope":"secular geometry only; long clone survival not exported"})
}
