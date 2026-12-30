//! Taylor, Fonseca & Glaser (2026), Constraining Planet Nine with Pulsar
//! Timing, arXiv:2611.28471v1, https://arxiv.org/abs/2611.28471.
//!
//! Sections 2-3 / Eqs.22-28 reconstruct the state from observer acceleration,
//! jerk and snap. We differentiate Newton's point-mass acceleration and solve
//! the positive cubic for distance, including the perturber in total GM.
//! Tests recover a blind injected eccentric, inclined orbit and demonstrate
//! the continuous distance/mass degeneracy when snap is absent.
//! Eqs.50-51 give circular 15 Mearth / 100 AU reference amplitudes:
//! acceleration/c ~8.9e-20 Hz and jerk/c ~1.8e-29 Hz^2.
//! The 1-day binary Pdot is ~7.7e-15; 200 Hz pulsar fddot ~3.5e-27 Hz^3.
//! The original pulsar noise ensemble and Uranus/Neptune timing mass fits are
//! NOT reproduced. Synthetic inversion accuracy is not an observational limit.
use nalgebra::Vector3;
use p9_core::analysis::thermal::C_LIGHT;
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN};
use p9_core::types::StateVector;
#[derive(Debug, Clone)]
pub struct Derivatives {
    pub acceleration: Vector3<f64>,
    pub jerk: Vector3<f64>,
    pub snap: Vector3<f64>,
}
/// AU/day^2, AU/day^3, AU/day^4; relative perturber state AU, AU/day.
pub fn derivatives(state: &StateVector, gm_planet: f64) -> Derivatives {
    let r = state.pos;
    let v = state.vel;
    let radius = r.norm();
    let q = r.dot(&v) / (radius * radius);
    let gravity = -(GM_SUN + gm_planet) * r / radius.powi(3);
    let acceleration = gm_planet * r / radius.powi(3);
    let jerk = gm_planet / radius.powi(3) * (v - 3.0 * q * r);
    let snap = gm_planet / radius.powi(3)
        * (gravity
            - 6.0 * q * v
            - 3.0 * ((v.norm_squared() + r.dot(&gravity)) / (radius * radius) - 5.0 * q * q) * r);
    Derivatives {
        acceleration,
        jerk,
        snap,
    }
}
/// All members of the acceleration+jerk family, indexed by arbitrary distance.
pub fn without_snap(d: &Derivatives, radius: f64) -> (StateVector, f64) {
    let a = d.acceleration.norm();
    let er = d.acceleration / a;
    let jrad = d.jerk.dot(&er);
    let u = -jrad / (2.0 * a);
    let w = (d.jerk - jrad * er) / a;
    (
        StateVector::new(radius * er, radius * (u * er + w)),
        a * radius * radius,
    )
}
/// Recover state and perturber GM. Returns None for inconsistent/degenerate snap.
pub fn invert(d: &Derivatives) -> Option<(StateVector, f64)> {
    let a = d.acceleration.norm();
    if a <= 0.0 {
        return None;
    }
    let er = d.acceleration / a;
    let jr = d.jerk.dot(&er);
    let u = -jr / (2.0 * a);
    let w = (d.jerk - jr * er) / a;
    let k = (d.snap.dot(&er) / a - 6.0 * u * u + 3.0 * w.norm_squared()) / 2.0;
    if !k.is_finite() || k <= 0.0 {
        return None;
    }
    let (mut lo, mut hi) = (0.0, 2.0 * (GM_SUN / k).cbrt() + 2.0 * a / k);
    for _ in 0..100 {
        let r = (lo + hi) / 2.0;
        if k * r.powi(3) - a * r * r - GM_SUN > 0.0 {
            hi = r;
        } else {
            lo = r;
        }
    }
    Some(without_snap(d, (lo + hi) / 2.0))
}
pub fn circular_amplitudes(mass_earth: f64, radius_au: f64) -> (f64, f64) {
    let gm = GM_SUN * EARTH_MASS_SOLAR * mass_earth;
    let state = StateVector::new(
        Vector3::new(radius_au, 0.0, 0.0),
        Vector3::new(0.0, ((GM_SUN + gm) / radius_au).sqrt(), 0.0),
    );
    let d = derivatives(&state, gm);
    (
        d.acceleration.norm() * AU_M / DAY_S.powi(2) / C_LIGHT,
        d.jerk.norm() * AU_M / DAY_S.powi(3) / C_LIGHT,
    )
}
