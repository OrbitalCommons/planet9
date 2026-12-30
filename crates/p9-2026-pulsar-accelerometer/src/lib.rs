//! Wang et al. (2026), Binary-pulsar Timing: A 3D Solar-System Accelerometer
//! and Unknown-Source Probe, arXiv:2609.29162v1,
//! https://arxiv.org/abs/2609.29162.
//!
//! Implements GLS vector reconstruction (Eq.4), directional profiling (Eq.5),
//! and a Gaussian boundary-aware version of Eq.6. Table I supplies three
//! mean vectors and marginal standard deviations in microarcsec/year.
//! The full correlated 26-source residual ensemble / component covariance is
//! not tabulated. We explicitly approximate each covariance as diagonal;
//! this is NOT a rerun of the published non-Gaussian million-draw analysis.
//! A uniform Fibonacci sphere computes the conservative envelope's 50/75/100%
//! directional limits against published 0.198/0.262/0.693 microarcsec/year.
//! This approximation MISSES those values; covariance information matters.
//! Newtonian observer-only mass horizons are additionally compared with
//! Table II's 10 Msun 0.391/0.338/0.209 pc; distant pulsar endpoint forces
//! are omitted, so these are local-source limits, not the full 12-kpc map.
use nalgebra::{Matrix3, Vector3};
use p9_core::analysis::thermal::C_LIGHT;
use p9_core::constants::{AU_M, DAY_S, GM_SUN, PC_AU, YEAR_DAYS};
use std::f64::consts::PI;
pub fn reconstruct(
    directions: &[Vector3<f64>],
    residuals: &[f64],
    sigma: &[f64],
) -> Option<(Vector3<f64>, Matrix3<f64>)> {
    assert!(directions.len() == residuals.len() && residuals.len() == sigma.len());
    let mut normal = Matrix3::zeros();
    let mut rhs = Vector3::zeros();
    for ((n, r), s) in directions.iter().zip(residuals).zip(sigma) {
        assert!(*s > 0.0);
        let h = -n;
        normal += h * h.transpose() / (s * s);
        rhs += h * (*r) / (s * s);
    }
    let cov = normal.try_inverse()?;
    Some((cov * rhs, cov))
}
/// Table I: MW2014, Gala2022, McMillan2017, in Galactic Cartesian axes.
pub const BASELINES: [([f64; 3], [f64; 3]); 3] = [
    ([-0.072, 0.060, 0.300], [0.131, 0.092, 0.165]),
    ([-0.152, 0.110, 0.313], [0.129, 0.091, 0.165]),
    ([-0.058, 0.086, 0.254], [0.147, 0.096, 0.167]),
];
pub fn directional_limit(direction: Vector3<f64>, mean: Vector3<f64>, cov: Matrix3<f64>) -> f64 {
    let weight = cov.try_inverse().expect("positive definite covariance");
    let den = direction.dot(&(weight * direction));
    let amplitude = direction.dot(&(weight * mean)) / den;
    amplitude.max(0.0) + 1.6448536269514722 / den.sqrt()
}
pub fn sky_limits(n: usize) -> Vec<f64> {
    assert!(n > 0);
    let mut limits = Vec::with_capacity(n);
    for i in 0..n {
        let z = 1.0 - 2.0 * (i as f64 + 0.5) / n as f64;
        let phi = i as f64 * PI * (3.0 - 5_f64.sqrt());
        let direction = Vector3::new(
            (1.0 - z * z).sqrt() * phi.cos(),
            (1.0 - z * z).sqrt() * phi.sin(),
            z,
        );
        let limit = BASELINES
            .iter()
            .map(|(m, s)| {
                directional_limit(
                    direction,
                    Vector3::from_column_slice(m),
                    Matrix3::from_diagonal(&Vector3::new(s[0] * s[0], s[1] * s[1], s[2] * s[2])),
                )
            })
            .fold(0.0, f64::max);
        limits.push(limit);
    }
    limits.sort_by(f64::total_cmp);
    limits
}
pub fn coverage_quantiles(n: usize) -> [f64; 3] {
    let v = sky_limits(n);
    [v[n / 2], v[3 * n / 4], v[n - 1]]
}
pub fn local_mass_reach_pc(mass_solar: f64, limit_uas_year: f64) -> f64 {
    let accel = limit_uas_year * 1e-6 / PC_AU / (YEAR_DAYS * DAY_S) * C_LIGHT;
    let gm_si = GM_SUN * mass_solar * AU_M.powi(3) / DAY_S.powi(2);
    (gm_si / accel).sqrt() / AU_M / PC_AU
}
