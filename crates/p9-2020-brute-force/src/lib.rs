//! Lawrence & Rogoszinski (2020), The Brute-Force Search for Planet Nine,
//! arXiv:2004.14980v3, https://arxiv.org/abs/2004.14980.
//!
//! Eqs. (2)-(5): transverse impulse, late-time angular deflection, and time
//! dependence. Eq. (5) states ~7e-9 rad for 5 Earth masses, 40 AU impact,
//! speed 0.001c. Page 3 states half the asymptotic deflection at total mission
//! time 2T, and fourfold sensitivity for halving probe speed. We check these
//! analytically and independently integrate Eq. (2) along a straight path.
//! This is not a flight design, VLBI noise simulation, or relativistic integrator.
use p9_core::analysis::thermal::C_LIGHT;
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN};

pub fn asymptotic_angle_rad(mass_earth: f64, impact_au: f64, speed_c: f64) -> f64 {
    let v = speed_c * C_LIGHT * DAY_S / AU_M;
    2.0 * GM_SUN * EARTH_MASS_SOLAR * mass_earth / (impact_au * v * v)
}
/// Time measured AFTER encounter, in units of outbound travel time T (Eq. 4).
pub fn angular_fraction(time_over_t: f64) -> f64 {
    time_over_t / (1.0 + time_over_t)
}
/// Midpoint quadrature of dimensionless Eq. 2 from x/rho=-extent to +extent.
/// The full integral is 2; returning its fraction makes the truncation explicit.
pub fn impulse_fraction(extent: f64, steps: usize) -> f64 {
    assert!(extent > 0.0 && steps > 0);
    let dx = 2.0 * extent / steps as f64;
    (0..steps)
        .map(|i| {
            let x = -extent + (i as f64 + 0.5) * dx;
            dx / (1.0 + x * x).powf(1.5)
        })
        .sum::<f64>()
        / 2.0
}
