//! Physical inputs from Naess et al. (2021), arXiv:2104.10264, Table 1,
//! transcribed from the Fortney et al. (2016) evolution models.
//!
//! These are radius/temperature inputs, not a fit to the printed fluxes.
//! Flux is computed with the shared exact Planck law at the printed central
//! frequencies. This does not integrate ACT bandpasses or recreate the
//! position-dependent moving-source detection pipeline.

use crate::survey_model::ActSurvey;
use p9_core::analysis::thermal::{thermal_flux_jy, R_EARTH_M};

pub const TABLE_DISTANCE_AU: f64 = 500.0;

/// One discrete evolutionary model; no interpolation/extrapolation in mass.
#[derive(Debug, Clone, Copy)]
pub struct EvolutionModel {
    pub mass_earth: f64,
    pub composition: &'static str,
    pub radius_earth: f64,
    pub temperature_k: f64,
    /// Table 1 comparison outputs at 98/150/229 GHz (never used as inputs).
    pub published_flux_mjy: [f64; 3],
}

/// Table 1, left/central/right composition columns for each mass.
pub const MODELS: [EvolutionModel; 6] = [
    EvolutionModel {
        mass_earth: 5.0,
        composition: "larger H/He envelope",
        radius_earth: 4.12,
        temperature_k: 36.7,
        published_flux_mjy: [3.9, 8.9, 18.0],
    },
    EvolutionModel {
        mass_earth: 5.0,
        composition: "nominal 2:1 ice:rock",
        radius_earth: 2.94,
        temperature_k: 42.2,
        published_flux_mjy: [2.3, 5.3, 11.0],
    },
    EvolutionModel {
        mass_earth: 5.0,
        composition: "ice-poor 1:2 ice:rock",
        radius_earth: 2.71,
        temperature_k: 38.9,
        published_flux_mjy: [1.8, 4.1, 8.5],
    },
    EvolutionModel {
        mass_earth: 10.0,
        composition: "larger H/He envelope",
        radius_earth: 5.09,
        temperature_k: 40.3,
        published_flux_mjy: [6.6, 15.0, 31.0],
    },
    EvolutionModel {
        mass_earth: 10.0,
        composition: "nominal 2:1 ice:rock",
        radius_earth: 3.46,
        temperature_k: 48.3,
        published_flux_mjy: [3.7, 8.5, 18.0],
    },
    EvolutionModel {
        mass_earth: 10.0,
        composition: "ice-poor 1:2 ice:rock",
        radius_earth: 3.16,
        temperature_k: 45.1,
        published_flux_mjy: [2.9, 6.6, 14.0],
    },
];

impl EvolutionModel {
    /// Exact monochromatic Planck flux in mJy, with Table 1 radius and T.
    pub fn flux_mjy(&self, distance_au: f64, frequency_hz: f64) -> f64 {
        1_000.0
            * thermal_flux_jy(
                self.temperature_k,
                self.radius_earth * R_EARTH_M,
                distance_au,
                frequency_hz,
            )
    }

    /// Uniform-flux-limit reach; not the full ACT spatial search envelope.
    pub fn reach_au(&self, survey: &ActSurvey) -> f64 {
        TABLE_DISTANCE_AU
            * (self.flux_mjy(TABLE_DISTANCE_AU, survey.frequency_hz) / survey.flux_limit_mjy).sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::survey_model::{NU_150_GHZ, NU_229_GHZ, NU_98_GHZ};

    #[test]
    fn table_one_flux_comparison_preserves_high_band_residual() {
        // The two low bands agree within the printed two-digit precision
        // (allow 2% for rounded R,T and band-centre evaluation). At 229 GHz
        // the monochromatic calculation is systematically 4-9% above Table 1;
        // retain this miss, rather than changing frequency or temperature.
        for model in MODELS {
            for (i, nu) in [NU_98_GHZ, NU_150_GHZ, NU_229_GHZ].iter().enumerate() {
                let ours = model.flux_mjy(TABLE_DISTANCE_AU, *nu);
                let residual = ours / model.published_flux_mjy[i] - 1.0;
                eprintln!(
                    "{} Mearth {}: {} GHz = {ours:.6} mJy, paper {}, residual {residual:.4}",
                    model.mass_earth,
                    model.composition,
                    nu / 1e9,
                    model.published_flux_mjy[i]
                );
                if i < 2 {
                    assert!(residual.abs() < 0.02);
                } else {
                    assert!((0.04..0.10).contains(&residual));
                }
            }
        }
    }

    #[test]
    fn reach_is_an_actual_flux_crossing_for_every_composition() {
        for model in MODELS {
            for survey in [
                ActSurvey::deepest(),
                ActSurvey::default(),
                ActSurvey::shallowest(),
            ] {
                let distance = model.reach_au(&survey);
                assert!(
                    (model.flux_mjy(distance, survey.frequency_hz) / survey.flux_limit_mjy - 1.0)
                        .abs()
                        < 1e-12
                );
                assert!(
                    model.flux_mjy(distance * 1.01, survey.frequency_hz) < survey.flux_limit_mjy
                );
            }
        }
    }
}
