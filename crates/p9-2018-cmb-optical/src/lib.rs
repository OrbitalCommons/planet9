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
//! The thermal-horizon calculation uses section 2's fiducial temperatures,
//! Table 1 depths, and the shared Planck function (not the Rayleigh-Jeans
//! approximation). The abstract's "few thousand AU" Neptune-like and
//! "several hundred AU" Earth-like future-survey reach are checked as ranges.
//! Figure 4 graph-read crossings are separately compared in the executable;
//! neither its plotted curves nor the input radius are used to normalize flux.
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

use p9_core::analysis::photometry::{mass_radius_neptunian, NEPTUNE_RADIUS_EARTH};
use p9_core::analysis::thermal::R_EARTH_M;
/// Table 1, 150 GHz point-source limits; Figure 3 identifies them as 5-sigma.
pub const SURVEYS: [(&str, f64); 3] = [("SPT-SZ", 3.4), ("SO", 1.7), ("CMB-S4", 0.4)];
/// Source: section 2 adopts 50 K for Neptune-like and 35 K for Earth-like.
/// Since T is fixed in the internally heated limit, F scales exactly as d^-2.
pub fn thermal_horizon_au(radius_earth: f64, temperature_k: f64, limit_mjy: f64) -> f64 {
    assert!(radius_earth > 0.0 && temperature_k > 0.0 && limit_mjy > 0.0);
    let flux = thermal_flux_jy(temperature_k, radius_earth * R_EARTH_M, 700.0, 150e9) * 1000.0;
    700.0 * (flux / limit_mjy).sqrt()
}
/// Both paper-like populations plus 5/10 Mearth extensions using the core's
/// Neptunian mass-radius prescription. The extensions are NOT paper fits.
pub fn detection_horizons() -> Vec<(&'static str, Vec<f64>)> {
    SURVEYS
        .iter()
        .map(|&(name, limit)| {
            (
                name,
                vec![
                    thermal_horizon_au(NEPTUNE_RADIUS_EARTH, 50.0, limit),
                    thermal_horizon_au(1.0, 35.0, limit),
                    thermal_horizon_au(mass_radius_neptunian(5.0), 50.0, limit),
                    thermal_horizon_au(mass_radius_neptunian(10.0), 50.0, limit),
                ],
            )
        })
        .collect()
}
