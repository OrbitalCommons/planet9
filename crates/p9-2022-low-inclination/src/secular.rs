//! Secular inclination geometry of 2016 SD106 under the four giant planets.
//!
//! At a ≈ 354 au the giant planets act on the object as an axisymmetric
//! ring about their invariable plane. The object's orbit normal precesses
//! around the invariable pole at a fixed "free" inclination i_free, so its
//! ecliptic inclination swings between |i_free − i_inv| and i_free + i_inv,
//! where i_inv is the tilt of the invariable plane to the ecliptic. The
//! precession rate at quadrupole order is
//!
//! ```text
//!   dΩ/dt = −(3/4) n Σ_j (m_j a_j²) / a² · cos i_free / (1 − e²)²
//! ```
//!
//! (the J2 of the ring, J2 R² = ½ Σ m_j a_j² / M☉).

use nalgebra::Vector3;
use p9_core::analysis::elements::mean_motion;

use p9_core::constants::{GM_SUN, TWO_PI, YEAR_DAYS};
use p9_core::integrator::whm::total_angular_momentum;
use p9_core::types::{cartesian_to_elements, MassiveBody, OrbitalElements};

/// Unit normal of an orbit with inclination `i` and node `omega_big`
/// (radians) in the reference (ecliptic) frame.
pub fn orbit_normal(i: f64, omega_big: f64) -> Vector3<f64> {
    Vector3::new(
        i.sin() * omega_big.sin(),
        -i.sin() * omega_big.cos(),
        i.cos(),
    )
}

/// Unit pole of the planets' invariable plane (barycentric total angular
/// momentum of Sun + `bodies`), in the bodies' frame.
pub fn invariable_pole(bodies: &[MassiveBody]) -> Vector3<f64> {
    total_angular_momentum(bodies).normalize()
}

/// Angle (radians) between the orbit normal of `el` and `pole`.
pub fn inclination_to_pole(el: &OrbitalElements, pole: &Vector3<f64>) -> f64 {
    orbit_normal(el.i, el.omega_big)
        .dot(pole)
        .clamp(-1.0, 1.0)
        .acos()
}

/// Ecliptic-inclination range (min, max) in radians swept by an orbit with
/// free inclination `i_free` precessing around a pole tilted `i_inv` from
/// the ecliptic pole.
pub fn ecliptic_inclination_range(i_free: f64, i_inv: f64) -> (f64, f64) {
    ((i_free - i_inv).abs(), i_free + i_inv)
}

/// Quadrupole nodal-precession period (years) of a test orbit `el` about
/// the invariable plane of `bodies`, with free inclination `i_free`.
pub fn quadrupole_nodal_period_yr(
    el: &OrbitalElements,
    bodies: &[MassiveBody],
    i_free: f64,
) -> f64 {
    let ring: f64 = bodies
        .iter()
        .map(|b| {
            let a_j = cartesian_to_elements(&b.state, GM_SUN + b.gm).a;
            b.mass * a_j * a_j
        })
        .sum();
    let n = mean_motion(el.a); // rad/day
    let one_minus_e2 = 1.0 - el.e * el.e;
    let rate = 0.75 * n * ring / (el.a * el.a) * i_free.cos() / (one_minus_e2 * one_minus_e2);
    TWO_PI / rate / YEAR_DAYS
}
