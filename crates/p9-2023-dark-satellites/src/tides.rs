//! Tidal heating of a captured satellite and its radio glow (Sec. 3).

use crate::reference::Perturber;
use p9_core::analysis::thermal::{thermal_flux_jy, C_LIGHT, H_PLANCK, K_BOLTZ};
use p9_core::constants::{EARTH_MASS_SOLAR, GM_SUN};
use p9_core::units::{gm_from_au3_day2, gm_sun, EARTH_MASS_KG, SOLAR_MASS_KG};
use std::f64::consts::PI;

/// Seconds per Julian year.
pub const YEAR_S: f64 = 3.155_76e7;

/// A satellite on an eccentric orbit about Planet Nine.
#[derive(Debug, Clone, Copy)]
pub struct Satellite {
    pub radius_m: f64,
    pub density_kg_m3: f64,
    /// Semi-major axis of the orbit about Planet Nine (m).
    pub a_m: f64,
    pub e: f64,
    /// Tidal response constant C of eq. (8), of order k2/Q.
    pub response: f64,
}

/// Gravitational constant (SI).
fn big_g() -> f64 {
    gm_sun().value / SOLAR_MASS_KG
}

/// Stefan-Boltzmann constant (W/m^2/K^4) from the fundamental constants.
fn stefan_boltzmann() -> f64 {
    2.0 * PI.powi(5) * K_BOLTZ.powi(4) / (15.0 * H_PLANCK.powi(3) * C_LIGHT.powi(2))
}

/// GM of Planet Nine (m^3/s^2).
fn gm_si(p9: &Perturber) -> f64 {
    gm_from_au3_day2(GM_SUN * p9.mass_earth * EARTH_MASS_SOLAR).value
}

/// Temperature (K) set by sunlight alone, eq. (7).
pub fn sunlit_temperature(a_au: f64) -> f64 {
    54.8 * (26.0 / a_au).sqrt()
}

/// Roche limit (m), `coefficient * (3 M / 4 pi rho)^(1/3)`. The coefficient is
/// 2^(1/3) = 1.26 for a rigid satellite and 2.44 for a fluid one.
pub fn roche_limit_m(p9: &Perturber, density_kg_m3: f64, coefficient: f64) -> f64 {
    let mass = p9.mass_earth * EARTH_MASS_KG;
    coefficient * (3.0 * mass / (4.0 * PI * density_kg_m3)).cbrt()
}

impl Satellite {
    pub fn mass_kg(&self) -> f64 {
        4.0 / 3.0 * PI * self.radius_m.powi(3) * self.density_kg_m3
    }

    /// Tidal heating rate (W), eq. (8).
    pub fn heating_w(&self, p9: &Perturber) -> f64 {
        let n = (gm_si(p9) / self.a_m.powi(3)).sqrt();
        10.5 * self.response * (self.radius_m * n).powi(5) * self.e * self.e / big_g()
    }

    /// Temperature (K) at which a black sphere radiates the tidal heat, eq. (9).
    pub fn temperature(&self, p9: &Perturber) -> f64 {
        let area = 4.0 * PI * self.radius_m * self.radius_m;
        (self.heating_w(p9) / (area * stefan_boltzmann())).powf(0.25)
    }

    /// Flux density (Jy) at `nu_hz` seen from the distance of Planet Nine's
    /// semi-major axis, eq. (10).
    pub fn flux_jy(&self, p9: &Perturber, nu_hz: f64) -> f64 {
        thermal_flux_jy(self.temperature(p9), self.radius_m, p9.a_au, nu_hz)
    }

    /// Time (yr) for tidal heat to warm the satellite from `t0` to `t1` (K)
    /// with no radiative loss.
    pub fn warming_time_yr(&self, p9: &Perturber, specific_heat: f64, t0: f64, t1: f64) -> f64 {
        self.mass_kg() * specific_heat * (t1 - t0) / self.heating_w(p9) / YEAR_S
    }

    /// The same time with a uniform-temperature satellite radiating as it
    /// warms: the integral of dT / (1 - (T/T_eq)^4), by the midpoint rule.
    /// Infinite if `t1` is at or above the equilibrium temperature.
    pub fn warming_time_radiating_yr(
        &self,
        p9: &Perturber,
        specific_heat: f64,
        t0: f64,
        t1: f64,
    ) -> f64 {
        let t_eq = self.temperature(p9);
        if t1 >= t_eq {
            return f64::INFINITY;
        }
        const STEPS: usize = 10_000;
        let dt = (t1 - t0) / STEPS as f64;
        let mean = (0..STEPS)
            .map(|i| 1.0 / (1.0 - ((t0 + (i as f64 + 0.5) * dt) / t_eq).powi(4)))
            .sum::<f64>()
            / STEPS as f64;
        mean * self.warming_time_yr(p9, specific_heat, t0, t1)
    }

    /// Eccentricity decay time e/|de/dt| (yr), eq. (11), with E the orbital
    /// energy G M m / 2a.
    pub fn eccentricity_decay_yr(&self, p9: &Perturber) -> f64 {
        let energy = gm_si(p9) * self.mass_kg() / (2.0 * self.a_m);
        let e2 = self.e * self.e;
        2.0 * e2 / (1.0 - e2) * energy / self.heating_w(p9) / YEAR_S
    }
}

/// Lowest frequency (Hz) in `[lo_hz, hi_hz]` at which the satellite reaches
/// `limit_jy`, by bisection on the rising thermal spectrum. `None` if it stays
/// below the limit throughout.
pub fn detection_threshold_hz(
    satellite: &Satellite,
    p9: &Perturber,
    limit_jy: f64,
    mut lo_hz: f64,
    mut hi_hz: f64,
) -> Option<f64> {
    if satellite.flux_jy(p9, hi_hz) < limit_jy {
        return None;
    }
    if satellite.flux_jy(p9, lo_hz) >= limit_jy {
        return Some(lo_hz);
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo_hz + hi_hz);
        if satellite.flux_jy(p9, mid) < limit_jy {
            lo_hz = mid;
        } else {
            hi_hz = mid;
        }
    }
    Some(hi_hz)
}
