//! Film data from p9-2020-brute-force; see its module documentation and headline tests.

use p9_2020_brute_force::{angular_fraction, asymptotic_angle_rad, impulse_fraction};
use serde_json::{Value, json};
pub fn export() -> Value {
    // Eq 5 fiducial case and its printed ~7e-9 rad.
    let angle = asymptotic_angle_rad(5.0, 40.0, 0.001);
    let curve: Vec<Value> = (0..=100)
        .map(|k| {
            let t = k as f64 / 10.0;
            json!({"time_over_t":t,"fraction":angular_fraction(t)})
        })
        .collect();
    json!({"angle_rad":angle,"published":7e-9,"mass_earth":5.0,"impact_au":40.0,"speed_c":0.001,"curve":curve,"numerical_impulse_fraction":impulse_fraction(100.0,100_000)})
}
