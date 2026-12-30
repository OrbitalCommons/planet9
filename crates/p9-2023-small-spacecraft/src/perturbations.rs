//! The perturbing accelerations of Sections 3-7, in AU/day².

use crate::flyby::Flyby;
use crate::orders::GM_P9;
use crate::reference::{
    AREA_M2, A_P9_AU, B_PERP_GAUSS, C_R, DENSITY_G_CM3, MASS_KG, N_H_CM3, R0_KM, S0_W_M2,
};
use nalgebra::Vector2;
use p9_core::analysis::thermal::C_LIGHT;
use p9_core::constants::{AU_KM, AU_M, DAY_S, GM_SUN};
use p9_core::initial_conditions::planets::giant_planets_j2000;

/// Proton mass (kg), CODATA 2018.
pub const M_H_KG: f64 = 1.672_621_923_69e-27;
/// Electron mass (g) and elementary charge (esu), CODATA 2018, for the
/// Gaussian-unit charging formula of Eq. (26).
pub const M_E_G: f64 = 9.109_383_701_5e-28;
pub const E_ESU: f64 = 4.803_204_712_6e-10;
/// m/s² to AU/day².
const SI_ACCELERATION: f64 = DAY_S * DAY_S / AU_M;

/// Planet Nine in the circular restricted three-body problem of Section 3,
/// seen from the nominal (Sun-fixed) frame: its direct pull, plus the
/// change in the Sun's pull because the Sun circles the barycentre.
pub fn planet_nine(flyby: &Flyby) -> impl Fn(f64, &Vector2<f64>, &Vector2<f64>) -> Vector2<f64> {
    let phase0 = flyby.p9_phase;
    let rate = Flyby::p9_mean_motion();
    let pi2 = GM_P9 / (GM_SUN + GM_P9);
    move |t, r, _v| {
        let phase = phase0 + rate * t;
        let unit = Vector2::new(phase.cos(), phase.sin());
        let p9 = (1.0 - pi2) * A_P9_AU * unit;
        let sun = -pi2 * A_P9_AU * unit;
        let (to_p9, to_sun) = (r - p9, r - sun);
        -GM_P9 * to_p9 / to_p9.norm().powi(3) - GM_SUN * to_sun / to_sun.norm().powi(3)
            + GM_SUN * r / r.norm().powi(3)
    }
}

/// Planet Nine held fixed at its initial position and pulling on the
/// spacecraft only: the two-body problem of Section 2.
pub fn planet_nine_fixed(
    flyby: &Flyby,
) -> impl Fn(f64, &Vector2<f64>, &Vector2<f64>) -> Vector2<f64> {
    let p9 = A_P9_AU * Vector2::new(flyby.p9_phase.cos(), flyby.p9_phase.sin());
    move |_t, r, _v| {
        let d = r - p9;
        -GM_P9 * d / d.norm().powi(3)
    }
}

/// Jupiter, Saturn, Uranus and Neptune as stationary masses at their
/// orbital radii (Section 4), all placed at heliocentric longitude
/// `longitude` (the paper does not say where). Radii and GM are those of
/// p9-core's DE440 J2000 states.
pub fn giant_planets(longitude: f64) -> impl Fn(f64, &Vector2<f64>, &Vector2<f64>) -> Vector2<f64> {
    let unit = Vector2::new(longitude.cos(), longitude.sin());
    let bodies: Vec<(f64, Vector2<f64>)> = giant_planets_j2000()
        .iter()
        .map(|b| (b.gm, b.state.pos.norm() * unit))
        .collect();
    move |_t, r, _v| {
        bodies.iter().fold(Vector2::zeros(), |acc, (gm, at)| {
            let d = r - at;
            acc - *gm * d / d.norm().powi(3)
        })
    }
}

/// Drag coefficient 1.4 n_H m_H A / M of Eq. (23) (1/AU): the deceleration
/// is this times v².
pub fn drag_coefficient() -> f64 {
    1.4 * N_H_CM3 * 1.0e6 * M_H_KG * AREA_M2 / MASS_KG * AU_M
}

/// Interstellar drag, Eq. (24): opposite to the velocity.
pub fn drag() -> impl Fn(f64, &Vector2<f64>, &Vector2<f64>) -> Vector2<f64> {
    let k = drag_coefficient();
    move |_t, _r, v| -k * v.norm() * v
}

/// Saturation charge number of Eq. (26) at `speed` (AU/day).
pub fn charge_number(speed: f64) -> f64 {
    let v_cgs = speed * AU_M * 100.0 / DAY_S;
    let width_cm = (MASS_KG * 1.0e3 / DENSITY_G_CM3).cbrt();
    M_E_G * v_cgs * v_cgs * width_cm / (E_ESU * E_ESU)
}

/// Lorentz acceleration e Z v B / (c M) of Eq. (25) at `speed` (AU/day²).
pub fn magnetic_acceleration(speed: f64) -> f64 {
    let v_cgs = speed * AU_M * 100.0 / DAY_S;
    let force_dyn = E_ESU * charge_number(speed) * v_cgs * B_PERP_GAUSS / (C_LIGHT * 100.0);
    force_dyn / (MASS_KG * 1.0e3) / 100.0 * SI_ACCELERATION
}

/// Lorentz force, Eq. (27): perpendicular to the velocity, in the plane.
pub fn magnetic() -> impl Fn(f64, &Vector2<f64>, &Vector2<f64>) -> Vector2<f64> {
    move |_t, _r, v| {
        let speed = v.norm();
        magnetic_acceleration(speed) * Vector2::new(-v.y, v.x) / speed
    }
}

/// Solar radiation pressure as an outward GM (AU³/day²): Eqs. (28)-(29),
/// S₀ R₀² C_R A / (c M).
pub fn radiation_gm() -> f64 {
    let r0_au = R0_KM / AU_KM;
    S0_W_M2 * C_R * AREA_M2 / (C_LIGHT * MASS_KG) * SI_ACCELERATION * r0_au * r0_au
}

/// Solar radiation pressure, Eq. (30): along the Sun-spacecraft line.
pub fn radiation_pressure() -> impl Fn(f64, &Vector2<f64>, &Vector2<f64>) -> Vector2<f64> {
    let gm = radiation_gm();
    move |_t, r, _v| gm * r / r.norm().powi(3)
}
