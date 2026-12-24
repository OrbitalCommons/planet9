//! Baxter et al. (2018), Planet X in CMB and Optical Galaxy Surveys,
//! arXiv:1812.08701v1, https://arxiv.org/abs/1812.08701.
//!
//! Eq. (3): ~10 arcmin half-year parallax at 700 AU. Section 3: a ~1.5 arcmin
//! beam corresponds to ~4700 AU. These are peak-to-peak baselines, not the
//! one-AU parallax semiamplitude. Section 4.3: 4 km asteroid, observer distance
//! 1 AU, ~0.1 mJy at 150 GHz and H~15 for geometric albedo 0.15.
//! Asteroid thermal calculation assumes solar distance also 1 AU and a
//! rapidly rotating blackbody, Bond albedo 0.15, no internal heat; those are
//! explicit reduced-model choices, not extra stated paper inputs.
//! No CMB map search, foreground confusion, or completeness is reproduced.
use p9_core::analysis::thermal::{solar_equilibrium_temp, thermal_flux_jy};
use p9_core::coords::parallax::annual_parallax_arcsec;

pub fn beam_distance_au(beam_arcmin: f64) -> f64 {
    annual_parallax_arcsec(1.0) / (60.0 * beam_arcmin)
}
/// Bind the section 4.3 asteroid size, frequency, and explicit thermal assumptions.
pub fn asteroid_flux_mjy() -> f64 {
    thermal_flux_jy(solar_equilibrium_temp(1.0, 0.15), 2000.0, 1.0, 150e9) * 1000.0
}
