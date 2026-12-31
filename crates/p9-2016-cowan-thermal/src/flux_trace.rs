//! Trace Eq. (2)'s empirical Neptune normalization separately from a blackbody.
//! Cowan et al. §2 quote Hildebrand et al.'s Neptune measurement as 25 Jy at
//! 1 mm, and Neptune's bolometric effective temperature as 60 K. Their
//! extrapolation assumes millimetre brightness scales with effective T.

use crate::sed::{P9Sed, COWAN_DISTANCE_AU, COWAN_FLUX_1MM_MJY, COWAN_TEMP_K, ONE_MM_M};
use p9_core::analysis::photometry::NEPTUNE_RADIUS_EARTH;
use p9_core::analysis::thermal::{
    photon_energy_ratio, planck_bnu, rayleigh_jeans_bnu, thermal_flux_jy, AU_M, C_LIGHT, H_PLANCK,
    JY, K_BOLTZ, R_EARTH_M,
};
use serde::Serialize;
use std::f64::consts::PI;

/// Observed Neptune 1 mm flux quoted in Cowan et al. §2 (Hildebrand et al. 1985).
pub const NEPTUNE_OBSERVED_1MM_JY: f64 = 25.0;
/// Neptune effective temperature quoted in Cowan et al. §2, not mm brightness T.
pub const NEPTUNE_EFFECTIVE_K: f64 = 60.0;
/// Rounded Neptune distance used to reconstruct the paper's approximate scaling.
/// This is the ~30 AU planetary distance, not a supplied observation ephemeris.
pub const NEPTUNE_REFERENCE_DISTANCE_AU: f64 = 30.0;

/// Empirical mm extrapolation from measured Neptune flux, not a Planck spectrum.
/// Valid only as the paper's RJ-tail approximation; do not extend into the IR.
pub fn neptune_scaled_mjy(radius_m: f64, temp_k: f64, distance_au: f64, lambda_m: f64) -> f64 {
    NEPTUNE_OBSERVED_1MM_JY
        * 1000.0
        * (radius_m / (NEPTUNE_RADIUS_EARTH * R_EARTH_M)).powi(2)
        * (temp_k / NEPTUNE_EFFECTIVE_K)
        * (NEPTUNE_REFERENCE_DISTANCE_AU / distance_au).powi(2)
        * (ONE_MM_M / lambda_m).powi(2)
}

/// Computed audit trail. Ratios multiply to paper headline / old blackbody.
#[derive(Debug, Serialize)]
pub struct FluxTrace {
    pub smaller_radius_m: f64,
    pub neptune_radius_m: f64,
    pub smaller_blackbody_mjy: f64,
    pub neptune_blackbody_mjy: f64,
    pub neptune_scaled_mjy: f64,
    pub neptune_scaled_2mm_mjy: f64,
    pub neptune_blackbody_60k_30au_jy: f64,
    pub neptune_rj_brightness_k: f64,
    pub neptune_planck_brightness_k: f64,
    pub radius_area_factor: f64,
    pub rayleigh_jeans_factor: f64,
    pub empirical_brightness_factor: f64,
    pub headline_rounding_factor: f64,
    pub headline_to_smaller_blackbody: f64,
    pub photon_energy_ratio: f64,
}

pub fn audit() -> FluxTrace {
    let small = P9Sed::cowan_fiducial();
    let radius = NEPTUNE_RADIUS_EARTH * R_EARTH_M;
    let nu = C_LIGHT / ONE_MM_M;
    let omega = PI * (radius / (NEPTUNE_REFERENCE_DISTANCE_AU * AU_M)).powi(2);
    let brightness = NEPTUNE_OBSERVED_1MM_JY * JY / omega;
    let t_rj = brightness * C_LIGHT.powi(2) / (2.0 * K_BOLTZ * nu.powi(2));
    let t_planck = H_PLANCK * nu
        / K_BOLTZ
        / (1.0 + 2.0 * H_PLANCK * nu.powi(3) / (C_LIGHT.powi(2) * brightness)).ln();
    let scaled = neptune_scaled_mjy(radius, COWAN_TEMP_K, COWAN_DISTANCE_AU, ONE_MM_M);
    let small_flux = small.thermal_flux_mjy(ONE_MM_M);
    FluxTrace {
        smaller_radius_m: small.radius_m(),
        neptune_radius_m: radius,
        smaller_blackbody_mjy: small_flux,
        neptune_blackbody_mjy: 1000.0
            * thermal_flux_jy(COWAN_TEMP_K, radius, COWAN_DISTANCE_AU, nu),
        neptune_scaled_mjy: scaled,
        neptune_scaled_2mm_mjy: neptune_scaled_mjy(
            radius,
            COWAN_TEMP_K,
            COWAN_DISTANCE_AU,
            2.0 * ONE_MM_M,
        ),
        neptune_blackbody_60k_30au_jy: thermal_flux_jy(
            NEPTUNE_EFFECTIVE_K,
            radius,
            NEPTUNE_REFERENCE_DISTANCE_AU,
            nu,
        ),
        neptune_rj_brightness_k: t_rj,
        neptune_planck_brightness_k: t_planck,
        radius_area_factor: (radius / small.radius_m()).powi(2),
        rayleigh_jeans_factor: rayleigh_jeans_bnu(COWAN_TEMP_K, nu) / planck_bnu(COWAN_TEMP_K, nu),
        empirical_brightness_factor: t_rj / NEPTUNE_EFFECTIVE_K,
        headline_rounding_factor: COWAN_FLUX_1MM_MJY / scaled,
        headline_to_smaller_blackbody: COWAN_FLUX_1MM_MJY / small_flux,
        photon_energy_ratio: photon_energy_ratio(COWAN_TEMP_K, nu),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn measured_neptune_normalization_recovers_both_paper_bands() {
        let a = audit();
        // Inputs are measured 25 Jy and 60 K, not the 30/8 mJy answers.
        assert_relative_eq!(
            a.neptune_scaled_mjy,
            30.612244897959183,
            max_relative = 1e-12
        );
        assert!((a.neptune_scaled_mjy / 30.0 - 1.0).abs() < 0.05);
        assert!((a.neptune_scaled_2mm_mjy / 8.0 - 1.0).abs() < 0.05);
        assert_relative_eq!(
            a.neptune_scaled_mjy / a.neptune_scaled_2mm_mjy,
            4.0,
            max_relative = 1e-12
        );
    }

    #[test]
    fn independent_si_blackbody_and_brightness_checks() {
        let a = audit();
        // Independent evaluation in SI, R = 3.865 * 6371000 m, d = 700 AU.
        assert_relative_eq!(
            a.neptune_blackbody_mjy,
            15.942086040043739,
            max_relative = 1e-8
        );
        // Recover the measured flux from its inferred Planck brightness T.
        assert_relative_eq!(
            thermal_flux_jy(
                a.neptune_planck_brightness_k,
                a.neptune_radius_m,
                NEPTUNE_REFERENCE_DISTANCE_AU,
                C_LIGHT / ONE_MM_M
            ),
            NEPTUNE_OBSERVED_1MM_JY,
            max_relative = 1e-12
        );
        assert!(a.neptune_planck_brightness_k > NEPTUNE_EFFECTIVE_K);
    }

    #[test]
    fn factors_close_without_changing_blackbody_physics() {
        let a = audit();
        let product = a.radius_area_factor
            * a.rayleigh_jeans_factor
            * a.empirical_brightness_factor
            * a.headline_rounding_factor;
        assert_relative_eq!(
            product,
            a.headline_to_smaller_blackbody,
            max_relative = 1e-12
        );
        assert!(a.rayleigh_jeans_factor < 1.21); // RJ alone cannot explain 2.5x.
        assert!(a.neptune_scaled_mjy > a.neptune_blackbody_mjy);
    }
}
