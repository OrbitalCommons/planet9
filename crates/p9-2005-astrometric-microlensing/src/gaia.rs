//! Gaia's precision and sampling as the paper assumes them (Sec. 3.1).

use crate::lens::{fitted_snr, simulate, Lens, Spread, Stars};
use nalgebra::Vector3;
use p9_core::coords::sky::galactic_to_ecliptic_matrix;
use rand::Rng;

/// Measurements averaged into one epoch.
const CLUSTER: f64 = 5.0;
/// Magnitude range of the stars.
const V_RANGE: (f64, f64) = (10.0, 20.0);

/// One-dimensional error of a single measurement (microarcsec), Eq. 7.
pub fn sigma_uas(v: f64) -> f64 {
    if v <= 12.5 {
        return 30.0;
    }
    let source = 30f64.powi(2) * 10f64.powf(0.4 * (v - 12.5));
    let background = 1000f64.powi(2) * 10f64.powf(0.8 * (v - 20.0));
    (source + background).sqrt()
}

/// Measurements of a star at ecliptic latitude `lat_deg`, Eq. 8.
pub fn measurements(lat_deg: f64) -> f64 {
    100.0 + 300.0 * (-((lat_deg.abs() - 35.0) / 10.0).abs().sqrt()).exp()
}

/// Ecliptic latitude (deg) of a galactic position (deg).
pub fn ecliptic_lat_deg(l_deg: f64, b_deg: f64) -> f64 {
    let (l, b) = (l_deg.to_radians(), b_deg.to_radians());
    let galactic = Vector3::new(b.cos() * l.cos(), b.cos() * l.sin(), b.sin());
    (galactic_to_ecliptic_matrix() * galactic)
        .z
        .asin()
        .to_degrees()
}

/// A lens in front of `density` stars per square arcsecond, whose counts rise
/// with magnitude as 10^(slope V). The paper uses a Galaxy model instead.
#[derive(Debug, Clone, Copy)]
pub struct Field {
    pub lens: Lens,
    pub density: f64,
    pub slope: f64,
}

impl Field {
    fn epochs(&self) -> usize {
        (measurements(self.lens.ecliptic_lat_deg) / CLUSTER).round() as usize
    }

    /// Magnitude below which a share `p` of the stars lies.
    fn magnitude(&self, p: f64) -> f64 {
        let (lo, hi) = (
            10f64.powf(self.slope * V_RANGE.0),
            10f64.powf(self.slope * V_RANGE.1),
        );
        (lo + p * (hi - lo)).log10() / self.slope
    }

    fn epoch_sigma(&self, p: f64) -> f64 {
        sigma_uas(self.magnitude(p)) / CLUSTER.sqrt()
    }

    /// Total S/N from Eq. 6, adding magnitudes in quadrature.
    pub fn fitted(&self) -> f64 {
        let steps = 10_000;
        let weight = (0..steps)
            .map(|i| self.epoch_sigma((i as f64 + 0.5) / steps as f64).powi(-2))
            .sum::<f64>()
            / steps as f64;
        fitted_snr(
            &self.lens,
            &Stars {
                density: self.density,
                sigma_uas: weight.sqrt().recip(),
                epochs: self.epochs(),
            },
        )
    }

    /// Total S/N from simulated screens of stars, Eq. 5.
    pub fn simulated(&self, trials: u64) -> Spread {
        simulate(&self.lens, self.density, self.epochs(), trials, |rng| {
            self.epoch_sigma(rng.gen())
        })
    }
}

/// Fig. 2's fields: name, galactic l and b (deg), stars per square arcsecond
/// down to V = 20, and the published total S/N.
pub const FIGURE_2: [(&str, f64, f64, f64, f64); 3] = [
    ("bulge", 10.0, 10.0, 1e-2, 94.4),
    ("anticentre", 180.0, 10.0, 1e-3, 16.5),
    ("pole", 180.0, 80.0, 1e-5, 1.4),
];
