//! The numbers the paper states in its text, each from the formula printed
//! with it. Everything is in AU and days, GM in AU³/day².

use crate::reference::{
    A_P9_AU, E_P9, IMPACT_AU, KUIPER_MASS_EARTH, KUIPER_RADIUS_AU, MU_P9_EARTH,
};
use p9_core::analysis::thermal::C_LIGHT;
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN, YEAR_DAYS};
use p9_core::initial_conditions::planets::jupiter_j2000;
use std::f64::consts::PI;

/// Speed of light (AU/day).
pub const C_AU_DAY: f64 = C_LIGHT * DAY_S / AU_M;
/// GM of one Earth mass (AU³/day²).
pub const GM_EARTH: f64 = GM_SUN * EARTH_MASS_SOLAR;
/// GM of the paper's Planet Nine, 6.2 Earth masses (AU³/day²).
pub const GM_P9: f64 = MU_P9_EARTH * GM_EARTH;

/// Speed in AU/day from AU/yr.
pub fn au_per_year(v: f64) -> f64 {
    v / YEAR_DAYS
}

/// Speed in AU/day from a fraction of the speed of light.
pub fn speed_from_beta(beta: f64) -> f64 {
    beta * C_AU_DAY
}

/// Kinetic energy per unit mass over the potential energy in the field of
/// Planet Nine at `impact_au` (Section 2).
pub fn kinetic_over_potential(speed: f64, impact_au: f64) -> f64 {
    0.5 * speed * speed / (GM_P9 / impact_au)
}

/// Two-body deflection angle 2μ/(ρv²) (rad), Eq. (15).
pub fn deflection_angle(speed: f64, impact_au: f64) -> f64 {
    2.0 * GM_P9 / (impact_au * speed * speed)
}

/// The same over a finite symmetric window of half-length `half_au` along
/// the track: Eq. (12) evaluated at ±T instead of ±∞.
pub fn windowed_deflection_angle(speed: f64, impact_au: f64, half_au: f64) -> f64 {
    deflection_angle(speed, impact_au) * half_au
        / (half_au * half_au + impact_au * impact_au).sqrt()
}

/// Pull of Planet Nine at the impact parameter (AU/day²).
pub fn p9_acceleration() -> f64 {
    GM_P9 / (IMPACT_AU * IMPACT_AU)
}

/// Solar acceleration at Planet Nine over Planet Nine's at the impact
/// parameter, Eq. (16).
pub fn sun_over_p9_acceleration() -> f64 {
    (GM_SUN / (A_P9_AU * A_P9_AU)) / p9_acceleration()
}

/// The same for the tidal accelerations, Eq. (17).
pub fn sun_over_p9_tide() -> f64 {
    (GM_SUN / A_P9_AU.powi(3)) / (GM_P9 / IMPACT_AU.powi(3))
}

/// Complete elliptic integrals K(k) and E(k) by the arithmetic-geometric
/// mean.
pub fn elliptic_ke(k: f64) -> (f64, f64) {
    let (mut a, mut b, mut c) = (1.0_f64, (1.0 - k * k).sqrt(), k);
    let (mut sum, mut pow) = (0.5 * c * c, 0.5);
    while c.abs() > 1e-16 {
        let (an, bn) = (0.5 * (a + b), (a * b).sqrt());
        c = 0.5 * (a - b);
        pow *= 2.0;
        sum += pow * c * c;
        a = an;
        b = bn;
    }
    let big_k = PI / (2.0 * a);
    (big_k, big_k * (1.0 - sum))
}

/// In-plane attraction per unit mass of a uniform ring of `gm` and radius
/// `ring_au` at distance `r_au` > radius from its centre (AU/day²): the
/// closed form behind Eq. (21),
/// (GM / πr) [ K(k)/(r+R) + E(k)/(r−R) ], k² = 4rR/(r+R)².
pub fn ring_attraction(gm: f64, ring_au: f64, r_au: f64) -> f64 {
    let k = (4.0 * r_au * ring_au).sqrt() / (r_au + ring_au);
    let (big_k, big_e) = elliptic_ke(k);
    gm / (PI * r_au) * (big_k / (r_au + ring_au) + big_e / (r_au - ring_au))
}

/// Pull of Planet Nine at the impact parameter over the Kuiper Belt ring's
/// at 380 AU, Eq. (22).
pub fn p9_over_kuiper() -> f64 {
    p9_acceleration() / ring_attraction(KUIPER_MASS_EARTH * GM_EARTH, KUIPER_RADIUS_AU, A_P9_AU)
}

/// Frame-dragging acceleration of Eq. (31) for position and velocity
/// perpendicular to the angular momentum per unit mass `j`:
/// (1+γ) GM v J / (c² r³) with γ = 1.
pub fn frame_dragging(gm: f64, r_au: f64, speed: f64, j: f64) -> f64 {
    2.0 * gm * speed * j / (C_AU_DAY * C_AU_DAY * r_au.powi(3))
}

/// Jupiter's orbital angular momentum per unit mass, |r × v| of p9-core's
/// DE440 state (AU²/day).
pub fn jupiter_specific_angular_momentum() -> f64 {
    let s = jupiter_j2000().state;
    s.pos.cross(&s.vel).norm()
}

/// Eq. (32): Planet Nine's pull over the solar system's frame-dragging at
/// 380 AU.
pub fn p9_over_frame_dragging_solar_system(speed: f64) -> f64 {
    p9_acceleration() / frame_dragging(GM_SUN, A_P9_AU, speed, jupiter_specific_angular_momentum())
}

/// Eq. (34): ... over the frame-dragging from Planet Nine's orbital
/// angular momentum, which Eq. (33) writes as sqrt(a μ_P9 (1 − e²)) with
/// Planet Nine's own μ.
pub fn p9_over_frame_dragging_p9_orbit(speed: f64) -> f64 {
    let j = (A_P9_AU * GM_P9 * (1.0 - E_P9 * E_P9)).sqrt();
    p9_acceleration() / frame_dragging(GM_P9, IMPACT_AU, speed, j)
}

/// Eq. (36): ... over the frame-dragging of an extremal black hole,
/// J = GM/c (Eq. 35).
pub fn p9_over_frame_dragging_black_hole(speed: f64) -> f64 {
    p9_acceleration() / frame_dragging(GM_P9, IMPACT_AU, speed, GM_P9 / C_AU_DAY)
}

/// Schwarzschild acceleration of Eq. (37) for velocity along the radius and
/// β = γ = 1: (GM / c² r²) (4GM/r + 3v²).
pub fn schwarzschild(gm: f64, r_au: f64, speed: f64) -> f64 {
    gm / (C_AU_DAY * C_AU_DAY * r_au * r_au) * (4.0 * gm / r_au + 3.0 * speed * speed)
}

/// Eq. (38): Planet Nine's pull over the Sun's Schwarzschild term at 380 AU.
pub fn p9_over_schwarzschild_sun(speed: f64) -> f64 {
    p9_acceleration() / schwarzschild(GM_SUN, A_P9_AU, speed)
}

/// Eq. (39): ... over Planet Nine's own Schwarzschild term at the impact
/// parameter.
pub fn p9_over_schwarzschild_p9(speed: f64) -> f64 {
    p9_acceleration() / schwarzschild(GM_P9, IMPACT_AU, speed)
}

/// Geodetic term of Eq. (40) with γ = 1 for Planet Nine on a circular
/// orbit and the spacecraft velocity in the orbital plane:
/// 3 GM_sun h v / (c² R³), h = sqrt(GM_sun R).
pub fn geodetic(speed: f64) -> f64 {
    let h = (GM_SUN * A_P9_AU).sqrt();
    3.0 * GM_SUN * h * speed / (C_AU_DAY * C_AU_DAY * A_P9_AU.powi(3))
}

/// Eq. (41): Planet Nine's pull over the geodetic term.
pub fn p9_over_geodetic(speed: f64) -> f64 {
    p9_acceleration() / geodetic(speed)
}
