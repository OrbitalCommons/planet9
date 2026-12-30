//! Di & Shi (2023), Can Planet 9 be an Axion Star?, PRD 108, 103038,
//! arXiv:2308.07263v2, https://arxiv.org/abs/2308.07263.
//!
//! Solve simultaneous constraints, not just substitute the published solutions:
//! Eq.14 with g*=106.75 and Omega h^2=0.12 sets fa(m); the QCD relation
//! fa=6e11*(1e-5 eV/m) GeV intersects it near m=1.17e-6 eV, fa=5.11e12 GeV.
//! Eq.18 then yields maximum mass 5.24e-10 solar masses (section IV).
//! Replacing the QCD relation by Mmax=5 Earth masses yields the ALP solution
//! m~3.19e-10 eV, fa~3.98e13 GeV and Eq.19 radius ~6.14e4 km.
//! Two-photon frequency is E/(2h), consistent with the natural-unit m/(4pi).
//! These are conditional particle models, not evidence for Planet Nine.
//! Capture rates, stimulated decay and radio telescope noise are not modeled.
use p9_core::analysis::thermal::H_PLANCK;
use p9_core::constants::EARTH_MASS_SOLAR;
/// Eq.14 at the paper's fiducial abundance and relativistic degrees of freedom.
pub fn abundance_fa_gev(mass_ev: f64) -> f64 {
    5.32e12 * (mass_ev / 1e-6).powf(-0.25)
}
/// Eq.18 critical dilute-star mass, in solar masses.
pub fn maximum_mass_solar(mass_ev: f64, fa_gev: f64) -> f64 {
    1.2e-6 * (mass_ev / 1e-8).recip() * (fa_gev / 1e14)
}
/// Eq.19 minimum radius at that critical mass.
pub fn minimum_radius_km(mass_ev: f64, fa_gev: f64) -> f64 {
    780.0 * (mass_ev / 1e-8).recip() * (fa_gev / 1e14).recip()
}
/// Bracket a monotonic decreasing residual in log10 axion mass (eV).
fn solve(residual: impl Fn(f64) -> f64) -> f64 {
    let (mut lo, mut hi) = (-14.0, -3.0);
    assert!(residual(10_f64.powf(lo)) > 0.0 && residual(10_f64.powf(hi)) < 0.0);
    for _ in 0..100 {
        let mid = (lo + hi) / 2.0;
        if residual(10_f64.powf(mid)) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    10_f64.powf((lo + hi) / 2.0)
}
pub fn qcd_abundance_solution() -> (f64, f64) {
    let m = solve(|m| 6e6 / m / abundance_fa_gev(m) - 1.0);
    (m, abundance_fa_gev(m))
}
pub fn planet_mass_solution(mass_earth: f64) -> (f64, f64) {
    assert!(mass_earth > 0.0);
    let m = solve(|m| {
        maximum_mass_solar(m, abundance_fa_gev(m)) / (mass_earth * EARTH_MASS_SOLAR) - 1.0
    });
    (m, abundance_fa_gev(m))
}
pub fn decay_photon_hz(mass_ev: f64) -> f64 {
    mass_ev * 1.602176634e-19 / (2.0 * H_PLANCK)
}
