//! From an allowed extra precession to a minimum distance for X.

use crate::precession::{direction, PerihelionResponse};
use crate::reference::{A_BARY_MAX_M_S2, MARS_CORRECTION_MAS_CY, MARS_UNCERTAINTY_MAS_CY};
use p9_core::constants::{AU_M, DAY_S, DEG2RAD};
use p9_core::coords::parallax::ARCSEC_PER_RAD;
use p9_core::units::DAYS_PER_CENTURY;

/// One milliarcsecond per century in rad/day.
pub const MAS_PER_CY: f64 = 1e-3 / ARCSEC_PER_RAD / DAYS_PER_CENTURY;

/// Interval of extra perihelion precession the ephemerides allow, rad/day.
#[derive(Debug, Clone, Copy)]
pub struct Allowance {
    pub min: f64,
    pub max: f64,
}

impl Allowance {
    /// Mars' correction plus or minus its uncertainty (Table 1).
    pub fn mars() -> Self {
        Self {
            min: (MARS_CORRECTION_MAS_CY - MARS_UNCERTAINTY_MAS_CY) * MAS_PER_CY,
            max: (MARS_CORRECTION_MAS_CY + MARS_UNCERTAINTY_MAS_CY) * MAS_PER_CY,
        }
    }

    /// Largest tidal parameter K (day^-2) a precession coefficient permits.
    /// Infinite where the coefficient vanishes.
    pub fn k_max(&self, coefficient: f64) -> f64 {
        if coefficient > 0.0 {
            self.max / coefficient
        } else {
            self.min / coefficient
        }
    }
}

/// Minimum distance (AU) of a body with parameter `gm` (AU^3/day^2), eq. (39).
pub fn min_distance_au(gm: f64, k_max: f64) -> f64 {
    (gm / k_max).cbrt()
}

/// Precession rate (rad/day) that would put the minimum distance at `r_au`.
pub fn implied_rate(gm: f64, r_au: f64, coefficient: f64) -> f64 {
    coefficient * gm / r_au.powi(3)
}

/// Minimum distances sampled over the sky, `(lon_deg, lat_deg, r_au)`, at the
/// centres of cells `step_deg` on a side.
pub fn sky_map(
    response: &PerihelionResponse,
    allowance: &Allowance,
    gm: f64,
    step_deg: f64,
) -> Vec<(f64, f64, f64)> {
    let n_lon = (360.0 / step_deg).round() as usize;
    let n_lat = (180.0 / step_deg).round() as usize;
    let mut map = Vec::with_capacity(n_lon * n_lat);
    for j in 0..n_lat {
        let lat = -90.0 + (j as f64 + 0.5) * step_deg;
        for i in 0..n_lon {
            let lon = (i as f64 + 0.5) * step_deg;
            let c = response.coefficient(&direction(lon * DEG2RAD, lat * DEG2RAD));
            map.push((lon, lat, min_distance_au(gm, allowance.k_max(c))));
        }
    }
    map
}

/// Fraction of the sky where the minimum distance is below `r_au`.
pub fn sky_fraction_below(map: &[(f64, f64, f64)], r_au: f64) -> f64 {
    let weight = |lat: f64| (lat * DEG2RAD).cos();
    let total: f64 = map.iter().map(|&(_, lat, _)| weight(lat)).sum();
    let below: f64 = map
        .iter()
        .filter(|&&(_, _, r)| r < r_au)
        .map(|&(_, lat, _)| weight(lat))
        .sum();
    below / total
}

/// Minimum distances around the ecliptic at whole degrees of longitude.
pub fn ecliptic_profile(response: &PerihelionResponse, allowance: &Allowance, gm: f64) -> Vec<f64> {
    (0..360)
        .map(|lon| {
            let c = response.coefficient(&direction(lon as f64 * DEG2RAD, 0.0));
            min_distance_au(gm, allowance.k_max(c))
        })
        .collect()
}

/// Longitudes (deg) of the local maxima of a 360-point periodic profile.
pub fn peak_longitudes(profile: &[f64]) -> Vec<usize> {
    let n = profile.len();
    (0..n)
        .filter(|&i| profile[i] > profile[(i + n - 1) % n] && profile[i] >= profile[(i + 1) % n])
        .collect()
}

/// Pulsar-timing minimum distance (AU), `sqrt(GM / A_bary)` (Table 3).
pub fn pulsar_distance_au(gm: f64) -> f64 {
    let a_au_day2 = A_BARY_MAX_M_S2 * DAY_S * DAY_S / AU_M;
    (gm / a_au_day2).sqrt()
}
