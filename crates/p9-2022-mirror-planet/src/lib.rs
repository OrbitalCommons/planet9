//! Wang et al. (2022), The Possibility of Mirror Planet as Planet Nine in
//! Solar System, arXiv:2210.04147v1, https://arxiv.org/abs/2210.04147.
//!
//! Equations 8-16 specify an isothermal ordinary-hydrogen envelope in the
//! harmonic gravitational potential of uniform-density mirror matter.
//! We derive the density scale from Eq.9 (rather than using rounded Eq.13),
//! normalize its Gaussian density by the ordinary mass, and solve Eq.16 for
//! the optical surface at 1e-7 g/cm^3. Eqs.17-18 then predict brightness.
//! Figure 1 covers ~26.5-29 mag for 5/10 Earth masses, ordinary mass fractions
//! 0.01%-10%, T=10-50 K, density 1 g/cm^3, albedo 0.3, and distance 700 AU.
//! The model is conditional on mirror matter; it is not evidence it exists.
//! Infinite-envelope normalization assumes the optical radius lies inside
//! the mirror body. The returned radius is checked against that body radius.
use p9_core::analysis::thermal::K_BOLTZ;
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN, PC_AU};
use std::f64::consts::PI;
/// CODATA 2018 gravitational constant and proton mass (SI).
const G_SI: f64 = 6.67430e-11;
const PROTON_KG: f64 = 1.67262192369e-27;
const DENSITY_KG_M3: f64 = 1000.0;
const OPTICAL_DENSITY_KG_M3: f64 = 1e-4;
/// Eq.9 with lambda=1/T; molecular hydrogen is two proton masses.
pub fn density_scale_m(temperature_k: f64) -> f64 {
    (3.0 * K_BOLTZ * temperature_k / (4.0 * PI * PROTON_KG * G_SI * DENSITY_KG_M3)).sqrt()
}
#[derive(Debug)]
pub struct Envelope {
    pub scale_m: f64,
    pub optical_radius_m: f64,
    pub mirror_radius_m: f64,
    pub magnitude: f64,
}
pub fn envelope(mass_earth: f64, ordinary_fraction: f64, temperature_k: f64) -> Envelope {
    assert!(
        mass_earth > 0.0
            && ordinary_fraction > 0.0
            && ordinary_fraction < 1.0
            && temperature_k > 0.0
    );
    let total_kg = mass_earth * GM_SUN * EARTH_MASS_SOLAR * AU_M.powi(3) / (DAY_S.powi(2) * G_SI);
    let scale_m = density_scale_m(temperature_k);
    let central_density = total_kg * ordinary_fraction / (PI.powf(1.5) * scale_m.powi(3));
    assert!(central_density > OPTICAL_DENSITY_KG_M3);
    let optical_radius_m = scale_m * (central_density / OPTICAL_DENSITY_KG_M3).ln().sqrt();
    let mirror_radius_m =
        (3.0 * total_kg * (1.0 - ordinary_fraction) / (4.0 * PI * DENSITY_KG_M3)).cbrt();
    assert!(
        optical_radius_m < mirror_radius_m,
        "optical surface outside uniform mirror interior"
    );
    // Eq.18: adopt solar absolute V magnitude 4.83; distance modulus uses pc.
    // This is the paper's isotropic reflected-luminosity convention (Eq.17),
    // not the geometric-albedo opposition convention of core photometry.
    let reflected_fraction = 0.3 * optical_radius_m.powi(2) / (4.0 * (700.0 * AU_M).powi(2));
    let magnitude = 4.83 - 2.5 * reflected_fraction.log10() - 5.0 + 5.0 * (700.0 / PC_AU).log10();
    Envelope {
        scale_m,
        optical_radius_m,
        mirror_radius_m,
        magnitude,
    }
}
/// Grid over all Figure 1 masses/fractions and the full temperature interval.
pub fn magnitude_range() -> (f64, f64) {
    let (mut min, mut max) = (f64::INFINITY, f64::NEG_INFINITY);
    for mass in [5.0, 10.0] {
        for f in [0.0001, 0.001, 0.01, 0.1] {
            for t in 10..=50 {
                let m = envelope(mass, f, t as f64).magnitude;
                min = min.min(m);
                max = max.max(m);
            }
        }
    }
    (min, max)
}
