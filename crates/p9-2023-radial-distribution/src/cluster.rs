//! Plummer cluster of the paper's reference model (Sect. 2) and the
//! cluster-size scalings quoted in Sect. 5.

use std::f64::consts::PI;

use crate::encounter::MEAN_STELLAR_MASS_MSUN;

/// Reference cluster mass (stars and gas), M_sun (Sect. 2).
pub const CLUSTER_MASS_MSUN: f64 = 1200.0;

/// Plummer radius of the reference cluster, pc (Sect. 2).
pub const PLUMMER_RADIUS_PC: f64 = 0.35;

/// Number of stars in the simulated clusters (Sect. 2).
pub const N_STARS: f64 = 1000.0;

/// Sun's residence time in the cluster, Myr (Sect. 2).
pub const RESIDENCE_TIME_MYR: f64 = 10.0;

/// Central number density of a Plummer sphere, `3 N / (4 pi r_P^3)`, with
/// `N = M / <M*>` stars.
pub fn plummer_central_density_pc3(mass_msun: f64, r_plummer_pc: f64) -> f64 {
    let n = mass_msun / MEAN_STELLAR_MASS_MSUN;
    3.0 * n / (4.0 * PI * r_plummer_pc.powi(3))
}

/// Star count needed to raise `chi` by `chi_ratio` at fixed `r_P` and `T`
/// (`eta` proportional to `N`).
pub fn n_stars_for_chi_ratio(chi_ratio: f64) -> f64 {
    N_STARS * chi_ratio
}

/// Plummer radius needed to raise `chi` by `chi_ratio` at fixed `N` and `T`
/// with `eta` proportional to `r_P^-3`.
pub fn plummer_radius_for_chi_ratio(chi_ratio: f64) -> f64 {
    PLUMMER_RADIUS_PC / chi_ratio.cbrt()
}
