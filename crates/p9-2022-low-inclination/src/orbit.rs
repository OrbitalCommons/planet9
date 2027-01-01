//! The orbit of 2016 SD106 as published (Chen et al. 2022, §2 and Table 1),
//! and the closed-form quantities the paper derives from it: perihelion,
//! longitude of perihelion, its offset from the hypothetical planet, the
//! size implied by H and an albedo, and the nearest Neptune resonances.

use p9_core::constants::{DEG2RAD, GM_SUN, J2000, RAD2DEG, TWO_PI};
use p9_core::types::{OrbitalElements, P9Params};

/// Best-fit semi-major axis (au), §2: a = 354.23 ± 0.49 au.
pub const A_AU: f64 = 354.23;
/// 1σ on `A_AU` (au), §2.
pub const SIGMA_A_AU: f64 = 0.49;
/// Best-fit eccentricity, §2: e = 0.87973 ± 0.00014.
pub const E: f64 = 0.87973;
/// 1σ on `E`, §2.
pub const SIGMA_E: f64 = 0.00014;
/// Inclination (deg), §2: i = 4.8080 ± 0.0001°.
pub const I_DEG: f64 = 4.8080;
/// 1σ on `I_DEG` (deg), §2.
pub const SIGMA_I_DEG: f64 = 0.0001;
/// Longitude of ascending node (deg), §2: Ω = 219.494 ± 0.002°.
pub const NODE_DEG: f64 = 219.494;
/// 1σ on `NODE_DEG` (deg), §2.
pub const SIGMA_NODE_DEG: f64 = 0.002;
/// Argument of pericentre (deg), §2: ω = 163.032 ± 0.005.
pub const PERI_DEG: f64 = 163.032;
/// 1σ on `PERI_DEG` (deg), §2.
pub const SIGMA_PERI_DEG: f64 = 0.005;
/// Time of pericentre passage (JD), §2: 2464675.363 ± 0.84.
pub const T_PERI_JD: f64 = 2_464_675.363;
/// 1σ on `T_PERI_JD` (days), §2.
pub const SIGMA_T_PERI_D: f64 = 0.84;
/// Absolute magnitude, Table 1 (H = 6.8).
pub const H_TABLE: f64 = 6.8;
/// High (Haumea-family) albedo, §2: p ≃ 0.51.
pub const ALBEDO_HIGH: f64 = 0.51;
/// Generic low albedo, §2: p = 0.05.
pub const ALBEDO_LOW: f64 = 0.05;

/// Diameter–H–albedo constant (km): D = 1329 km / √p · 10^(−H/5). The same
/// constant as `p9_core::analysis::photometry::absolute_magnitude`.
const D_1329_KM: f64 = 1329.0;

/// Published best-fit elements at an ASSUMED J2000 osculating epoch, with the
/// mean anomaly set from the published pericentre time. `gm` is the central
/// GM the mean motion is computed with (AU³/day²).
pub fn elements_at_j2000(
    a: f64,
    e: f64,
    i_deg: f64,
    node_deg: f64,
    peri_deg: f64,
    t_peri_jd: f64,
    gm: f64,
) -> OrbitalElements {
    let n = (gm / a.powi(3)).sqrt(); // rad/day
    let m = (n * (J2000 - t_peri_jd)).rem_euclid(TWO_PI);
    OrbitalElements {
        a,
        e,
        i: i_deg * DEG2RAD,
        omega_big: node_deg * DEG2RAD,
        omega: peri_deg * DEG2RAD,
        mean_anomaly: m,
    }
}

/// The nominal orbit at assumed J2000 (epoch not supplied), heliocentric GM.
pub fn nominal_elements() -> OrbitalElements {
    elements_at_j2000(A_AU, E, I_DEG, NODE_DEG, PERI_DEG, T_PERI_JD, GM_SUN)
}

/// Perihelion distance q = a(1 − e) (au).
pub fn perihelion_au(el: &OrbitalElements) -> f64 {
    el.a * (1.0 - el.e)
}

/// Δϖ = ϖ − ϖ_P (deg), wrapped to (−180°, 180°].
pub fn delta_varpi_deg(el: &OrbitalElements, planet: &P9Params) -> f64 {
    let d = (el.longitude_of_perihelion() - (planet.omega_big + planet.omega)) * RAD2DEG;
    let w = d.rem_euclid(360.0);
    if w > 180.0 {
        w - 360.0
    } else {
        w
    }
}

/// Diameter (km) for absolute magnitude `h` and geometric albedo `p`:
/// D = 1329 km / √p · 10^(−H/5).
pub fn diameter_km(h: f64, albedo: f64) -> f64 {
    D_1329_KM / albedo.sqrt() * 10f64.powf(-h / 5.0)
}
