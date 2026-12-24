//! The order-of-magnitude estimates of Section 2.2.

use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN, YEAR_DAYS};

/// GM of one Earth mass (m³/s²).
pub const GM_EARTH_SI: f64 = GM_SUN * EARTH_MASS_SOLAR * (AU_M * AU_M * AU_M) / (DAY_S * DAY_S);

/// Pull of a planet of `mass_earth` at `distance_au` (m/s²), Eq. (2).
pub fn direct_acceleration(mass_earth: f64, distance_au: f64) -> f64 {
    let d = distance_au * AU_M;
    mass_earth * GM_EARTH_SI / (d * d)
}

/// Displacement a t² / 2 after `years` of a constant acceleration (m).
pub fn displacement_m(acceleration: f64, years: f64) -> f64 {
    let t = years * YEAR_DAYS * DAY_S;
    0.5 * acceleration * t * t
}

/// Angle subtended by `shift_m` at `distance_au` (micro-arcseconds), Eq. (3).
pub fn angular_shift_muas(shift_m: f64, distance_au: f64) -> f64 {
    (shift_m / (distance_au * AU_M)).to_degrees() * 3600.0e6
}
