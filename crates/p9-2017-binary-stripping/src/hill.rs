//! Hill radii quoted in Sect. 4: the trans-Plutonian perturber's and the
//! binary primary's.
//!
//! Both use p9-core's `MassiveBody::hill_radius`, r_H = d (m / 3 M_sun)^(1/3).
//! The paper does not say at which heliocentric distance `d` it evaluates
//! them; the quoted numbers are recovered at perihelion in both cases (the
//! perturber's q = a (1 − e) and the Table 1 q of 474640), which is the
//! smallest Hill radius along each orbit.

use p9_core::constants::{EARTH_MASS_SOLAR, GM_SUN};
use p9_core::types::{MassiveBody, StateVector};
use p9_core::units::SOLAR_MASS_KG;

/// Perturber orbit used in Sect. 4: a = 399.61 AU, e = 0.307.
pub const PERTURBER_A_AU: f64 = 399.61;
pub const PERTURBER_E: f64 = 0.307;
/// Randomized perturber mass range (Earth masses), Sect. 4.
pub const PERTURBER_MASS_RANGE_EARTH: (f64, f64) = (2.0, 20.0);
/// Binary primary mass (kg), Sect. 4.
pub const PRIMARY_MASS_KG: f64 = 2.1e19;
/// Perihelion distance of 474640 (AU), Table 1 heliocentric.
pub const VN112_Q_AU: f64 = 47.321;

fn body(mass_solar: f64) -> MassiveBody {
    MassiveBody {
        name: String::new(),
        gm: mass_solar * GM_SUN,
        mass: mass_solar,
        state: StateVector::zero(),
        radius_au: 0.0,
    }
}

/// Hill radius (AU) of the perturber of `mass_earth` Earth masses at the
/// perihelion of its Sect. 4 orbit.
pub fn perturber_hill_radius_au(mass_earth: f64) -> f64 {
    let q = PERTURBER_A_AU * (1.0 - PERTURBER_E);
    body(mass_earth * EARTH_MASS_SOLAR).hill_radius(q)
}

/// Hill radius (AU) of the binary primary at the perihelion of 474640.
pub fn primary_hill_radius_au() -> f64 {
    body(PRIMARY_MASS_KG / SOLAR_MASS_KG).hill_radius(VN112_Q_AU)
}
