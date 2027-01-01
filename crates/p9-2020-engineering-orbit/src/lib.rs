//! Finch & Galiazzo (2020), The Orbit of Planet Nine Derived from Engineering
//! Physics, arXiv:2001.09150v1, https://arxiv.org/abs/2001.09150.
//!
//! Page 15 gives a=233 AU, e=0.65, period 3556 yr, perihelion 82 AU.
//! Page 13 uses a DIFFERENT geometry r=84.4 AU, Delta=83.4 AU, H=-1.1,
//! G=0.15, phase 10 degrees, and quotes V=18.93. We apply the actual core
//! H-G law then audit that phase angle against the observer's one-AU orbit.
//! A 10-degree phase at 84.4 AU is impossible (maximum ~0.679 deg).
//! Seven proposed resonances on page 13 are tested by fractional period
//! mismatch; proximity to integer ratios is NOT evidence of libration.
//! We do not reproduce the paper's torque/mass estimator, orbital clustering,
//! or long-time stability claim. These checks neither establish an orbit nor
//! endorse the paper's inference of Planet Nine.
use p9_core::analysis::photometry::apparent_magnitude_with_phase;
use p9_core::constants::{DEG2RAD, GM_SUN, YEAR_DAYS};
use std::f64::consts::TAU;
pub fn period_years(a_au: f64) -> f64 {
    TAU * (a_au.powi(3) / GM_SUN).sqrt() / YEAR_DAYS
}
pub fn paper_phase_magnitude() -> f64 {
    apparent_magnitude_with_phase(-1.1, 84.4, 83.4, 10.0 * DEG2RAD, 0.15)
}
pub fn maximum_phase_deg(distance_au: f64) -> f64 {
    distance_au.recip().asin() / DEG2RAD
}
/// (Object, quoted period in yr, expected P9/object period ratio).
pub const RESONANCES: [(&str, f64, f64); 7] = [
    ("Sedna", 11400.0, 1.0 / 3.0),
    ("2013 RF98", 5600.0, 2.0 / 3.0),
    ("2000 OO67", 11500.0, 1.0 / 3.0),
    ("2010 VZ98", 1846.0, 2.0),
    ("1999 DP8", 1250.0, 3.0),
    ("2010 QQ7", 1233.0, 3.0),
    ("2015 VD168", 1233.0, 3.0),
];
pub fn resonance_offsets() -> Vec<(&'static str, f64)> {
    RESONANCES
        .iter()
        .map(|&(name, p, ratio)| (name, period_years(233.0) / (p * ratio) - 1.0))
        .collect()
}
