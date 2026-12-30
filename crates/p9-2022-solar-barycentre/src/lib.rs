//! Edmonds (2022), The sunspot number record supports the existence of Planet
//! 9 and the effect of planetary motion on solar activity, arXiv:2201.06745v3,
//! https://arxiv.org/abs/2201.06745.
//!
//! Reproduce the mechanical part, Eqs.1-4 and Table 1: coplanar circular
//! ephemerides and the mass-weighted Sun-to-barycentre distance. Numerically
//! sample 1600-2050 and compute its periodogram. Section 3/Figure 3 gives a
//! dominant ~19.5/19.8-year component without P9, ~11.9 yr with P9, and
//! secondary components near 8.4 and 29.6 yr. Table 1 supplies all initial
//! longitudes, periods, radii and masses including P9=7 Earth masses at 380 AU.
//! No longitude/period tuning is performed. The scalar norm's spectrum is
//! not a force spectrum. No sunspot series, causal mechanism, or statistical
//! significance of an association is reproduced or inferred.
use p9_core::constants::{DEG2RAD, RADIUS_SUN_AU, YEAR_DAYS};
use std::f64::consts::TAU;
/// (Earth masses, radius AU, period days, longitude degrees at Jan 1 1965).
const PLANETS: [(f64, f64, f64, f64); 9] = [
    (318.0, 5.2, 4332.0, 340.2),
    (95.0, 9.5, 10759.0, 260.6),
    (0.815, 0.72, 224.7, 146.2),
    (1.0, 1.0, 365.256, 24.9),
    (17.15, 30.07, 60195.0, 152.6),
    (14.53, 19.19, 30688.0, 86.7),
    (0.055, 0.387, 87.969, 85.2),
    (0.107, 1.524, 687.0, 63.8),
    (7.0, 380.0, 2_700_000.0, 60.0),
];
pub fn barycentre_solar_radii(year: f64, include_p9: bool) -> f64 {
    let (mut x, mut y, mut mass) = (0.0, 0.0, 333_000.0);
    let count = if include_p9 { 9 } else { 8 };
    for &(m, r, p, l) in &PLANETS[..count] {
        let angle = TAU * (year - 1965.0) * YEAR_DAYS / p + l * DEG2RAD;
        x += m * r * angle.cos();
        y += m * r * angle.sin();
        mass += m;
    }
    x.hypot(y) / mass / RADIUS_SUN_AU
}
/// Uniform 0.1-year samples; mean removed before spectral calculation.
pub fn series(include_p9: bool) -> Vec<f64> {
    let mut v: Vec<_> = (0..4500)
        .map(|i| barycentre_solar_radii(1600.0 + i as f64 * 0.1, include_p9))
        .collect();
    let mean = v.iter().sum::<f64>() / v.len() as f64;
    for x in &mut v {
        *x -= mean;
    }
    v
}
pub fn spectral_power(series: &[f64], period_years: f64) -> f64 {
    let (mut c, mut s) = (0.0, 0.0);
    for (i, &x) in series.iter().enumerate() {
        let a = TAU * i as f64 * 0.1 / period_years;
        c += x * a.cos();
        s += x * a.sin();
    }
    (c * c + s * s) / (series.len() as f64).powi(2)
}
/// Direct periodogram grid at 0.01-year spacing (not fitted to any SSN data).
pub fn peak_period(series: &[f64], min: f64, max: f64) -> f64 {
    let count = ((max - min) / 0.01).ceil() as usize;
    (0..=count)
        .map(|i| min + i as f64 * 0.01)
        .max_by(|a, b| spectral_power(series, *a).total_cmp(&spectral_power(series, *b)))
        .unwrap()
}
