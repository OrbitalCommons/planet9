//! S/N with which a survey sees a distant planet deflect background stars.

use p9_core::constants::EARTH_MASS_SOLAR;
use p9_core::coords::parallax::ARCSEC_PER_RAD;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use std::f64::consts::{PI, SQRT_2, TAU};

/// 4G / (c^2 AU) (arcsec per solar mass), Sec. 2.
pub const KAPPA: f64 = 8.144e-3;
/// Length of the Gaia mission (yr), Sec. 3.1.
const MISSION_YR: f64 = 5.0;

/// A body in a circular orbit.
#[derive(Debug, Clone, Copy)]
pub struct Lens {
    pub mass_earth: f64,
    pub distance_au: f64,
    pub ecliptic_lat_deg: f64,
}

/// A screen of equally bright stars, each measured at `epochs` even times.
#[derive(Debug, Clone, Copy)]
pub struct Stars {
    /// Stars per square arcsecond.
    pub density: f64,
    /// Astrometric error per epoch and axis (microarcsec).
    pub sigma_uas: f64,
    pub epochs: usize,
}

impl Lens {
    pub fn parallax_arcsec(&self) -> f64 {
        ARCSEC_PER_RAD / self.distance_au
    }

    /// Squared Einstein radius (arcsec^2), Eq. 2.
    pub fn einstein_sq(&self) -> f64 {
        KAPPA * self.mass_earth * EARTH_MASS_SOLAR * self.parallax_arcsec()
    }

    /// Offsets in ecliptic longitude and latitude (arcsec) at time `t_yr`, for
    /// orbital phase `phase` and proper-motion angle `gamma` (rad), Eqs. 3-4.
    fn offset(&self, t_yr: f64, phase: f64, gamma: f64) -> (f64, f64) {
        let parallax = self.parallax_arcsec();
        // v_X = v_earth / sqrt(D), and the Earth covers 2 pi AU a year.
        let motion = TAU * parallax / self.distance_au.sqrt() * t_yr;
        let (sin, cos) = (TAU * t_yr + phase).sin_cos();
        let sin_lat = self.ecliptic_lat_deg.to_radians().sin();
        (
            parallax * sin + motion * gamma.cos(),
            -parallax * sin_lat * cos + motion * gamma.sin(),
        )
    }
}

/// Approximate S/N the paper fits to its simulations, Eq. 6.
pub fn fitted_snr(lens: &Lens, stars: &Stars) -> f64 {
    let in_parallax_circle = stars.density * PI * lens.parallax_arcsec().powi(2);
    10.0 / (SQRT_2 * stars.sigma_uas)
        * lens.mass_earth
        * (1e3 / lens.distance_au)
        * (stars.density / 1e-3).sqrt()
        * (stars.epochs as f64 / 40.0).sqrt()
        * (1.0 + lens.ecliptic_lat_deg.abs().to_radians().sin())
        * in_parallax_circle.sqrt().min(1.0)
}

/// Summed squared shift of one star at `(x, y)` about its mean position
/// (arcsec^2), the inner sum of Eq. 5, for a lens seen at each `track` point.
fn shift_power(track: &[(f64, f64)], x: f64, y: f64, einstein_sq: f64) -> f64 {
    let (mut sx, mut sy, mut squares) = (0.0, 0.0, 0.0);
    for &(lx, ly) in track {
        let (dx, dy) = (x - lx, y - ly);
        // Eq. 1 as a vector: u theta_E / (u^2 + 2).
        let scale = einstein_sq / (dx * dx + dy * dy + 2.0 * einstein_sq);
        let (ex, ey) = (scale * dx, scale * dy);
        sx += ex;
        sy += ey;
        squares += ex * ex + ey * ey;
    }
    squares - (sx * sx + sy * sy) / track.len() as f64
}

/// S/N of one random screen of stars, Eq. 5.
fn snr(
    lens: &Lens,
    density: f64,
    epochs: usize,
    sigma_uas: impl Fn(&mut StdRng) -> f64,
    rng: &mut StdRng,
) -> f64 {
    let (phase, gamma) = (rng.gen_range(0.0..TAU), rng.gen_range(0.0..TAU));
    let track: Vec<(f64, f64)> = (0..epochs)
        .map(|i| {
            let t = ((i as f64 + 0.5) / epochs as f64 - 0.5) * MISSION_YR;
            lens.offset(t, phase, gamma)
        })
        .collect();
    // Far stars add S/N^2 as distance^-4, so a field that reaches several
    // parallaxes and always holds tens of stars loses little.
    let half = (6.0 * lens.parallax_arcsec()).max(4.0 / density.sqrt());
    let mean_count = density * (2.0 * half).powi(2);
    let count = poisson(mean_count, rng);
    let einstein_sq = lens.einstein_sq();
    let total: f64 = (0..count)
        .map(|_| {
            let (x, y) = (rng.gen_range(-half..half), rng.gen_range(-half..half));
            shift_power(&track, x, y, einstein_sq) / sigma_uas(rng).powi(2)
        })
        .sum();
    (total / 2.0).sqrt() * 1e6
}

/// Poisson count as arrivals in unit-rate time.
fn poisson(mean: f64, rng: &mut StdRng) -> usize {
    let mut t = 0.0;
    let mut count = 0;
    loop {
        t -= (1.0 - rng.gen::<f64>()).ln();
        if t > mean {
            return count;
        }
        count += 1;
    }
}

/// Spread of S/N over random screens of stars.
#[derive(Debug, Clone, Copy)]
pub struct Spread {
    pub median: f64,
    pub mean: f64,
    pub rms: f64,
}

pub fn simulated_snr(lens: &Lens, stars: &Stars, trials: u64) -> Spread {
    simulate(lens, stars.density, stars.epochs, trials, |_| {
        stars.sigma_uas
    })
}

/// S/N over `trials` random screens of `density` stars per square arcsecond,
/// each star with an error per epoch (microarcsec) drawn from `sigma_uas`.
pub fn simulate(
    lens: &Lens,
    density: f64,
    epochs: usize,
    trials: u64,
    sigma_uas: impl Fn(&mut StdRng) -> f64 + Sync,
) -> Spread {
    let mut values: Vec<f64> = (0..trials)
        .into_par_iter()
        .map(|seed| {
            let rng = &mut StdRng::seed_from_u64(seed);
            snr(lens, density, epochs, &sigma_uas, rng)
        })
        .collect();
    values.sort_by(f64::total_cmp);
    let n = trials as f64;
    Spread {
        median: values[values.len() / 2],
        mean: values.iter().sum::<f64>() / n,
        rms: (values.iter().map(|v| v * v).sum::<f64>() / n).sqrt(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distant_star_sees_the_tidal_limit() {
        // A lens circling at radius r, far inside the star's distance d, moves
        // the star by theta_E^2 r / d^2 about its mean at every epoch.
        let (r, d, einstein_sq) = (1.0_f64, 1e3_f64, 1e-6_f64);
        let track: Vec<(f64, f64)> = (0..40).map(|i| (TAU * i as f64 / 40.0).sin_cos()).collect();
        let expected = 40.0 * (einstein_sq * r / (d * d)).powi(2);
        let found = shift_power(&track, d, 0.0, einstein_sq);
        assert!((found / expected - 1.0).abs() < 1e-4, "{found} {expected}");
    }
}
