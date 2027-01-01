//! Film data from p9-2026-pulsar-orbit; see its module documentation and headline tests.

use p9_2026_pulsar_orbit::circular_amplitudes;
use p9_core::constants::DAY_S;
use serde_json::{Value, json};
pub fn export() -> Value {
    // Eqs 50-51: circular 15 Earth masses at 100 AU.
    let (a, j) = circular_amplitudes(15.0, 100.0);
    let curve: Vec<Value> = (0..=60)
        .map(|k| {
            let r = 50.0 + 10.0 * k as f64;
            let (a, j) = circular_amplitudes(15.0, r);
            json!({"distance_au":r,"acceleration_over_c":a,"jerk_over_c":j})
        })
        .collect();
    json!({"curve":curve,"acceleration_over_c":a,"published":8.9e-20,"jerk_over_c":j,"published_jerk_over_c":1.8e-29,"binary_pdot":a*DAY_S,"spin_fddot":j*200.0,"mass_earth":15.0,"distance_au":100.0,"scope":"reference signal amplitudes, not observational mass limits"})
}
