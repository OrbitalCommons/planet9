//! The array: cost, diffraction scale, event rates and scheduling.

use crate::reference::{
    C_STATION_USD, C_TELESCOPE_USD, GAIA_DENSITY_G18_DEG2, GAIA_SLOPE, LAMBDA_0_M,
};
use p9_core::constants::{AU_KM, AU_M};

/// Capital cost N [C_s + C_t (d / 0.5 m)²] (USD), Eq. (1).
pub fn capital_cost_usd(n_telescopes: f64, diameter_m: f64) -> f64 {
    n_telescopes * (C_STATION_USD + C_TELESCOPE_USD * (diameter_m / 0.5).powi(2))
}

/// Diameter of the single telescope with the collecting area of
/// `n_telescopes` of `diameter_m` (m).
pub fn equivalent_aperture_m(n_telescopes: f64, diameter_m: f64) -> f64 {
    n_telescopes.sqrt() * diameter_m
}

/// Fresnel scale sqrt(λ₀ D_T / 2) for an occulter at `distance_au` (m),
/// Table 1.
pub fn fresnel_scale_m(distance_au: f64) -> f64 {
    (LAMBDA_0_M * distance_au * AU_M / 2.0).sqrt()
}

/// Sky density of useful Gaia stars brighter than `m_g` within 10° of the
/// ecliptic (deg⁻²), Section 3.3.
pub fn gaia_density_deg2(m_g: f64) -> f64 {
    GAIA_DENSITY_G18_DEG2 * 10.0_f64.powf(GAIA_SLOPE * (m_g - 18.0))
}

/// Length of a target's yearly apparent track at elongation above 50°,
/// 2 asin(1 AU / a) (degrees), Section 3.3.
pub fn annual_track_deg(a_au: f64) -> f64 {
    (2.0 * (1.0 / a_au).asin()).to_degrees()
}

/// Sky area a target's shadow-catching strip sweeps per year: the track
/// length times the array's angular width at the target (deg²).
pub fn annual_swept_area_deg2(a_au: f64, array_width_km: f64) -> f64 {
    annual_track_deg(a_au) * (array_width_km / (a_au * AU_KM)).to_degrees()
}

/// Expected number of observed occultations of stars brighter than `m_g`
/// by one target over the survey, Eqs. (3)-(4). `array_width_km` is the
/// effective length N × min(d_T, D).
pub fn expected_events(
    survey_years: f64,
    duty_cycle: f64,
    m_g: f64,
    a_au: f64,
    array_width_km: f64,
) -> f64 {
    duty_cycle
        * gaia_density_deg2(m_g)
        * survey_years
        * annual_swept_area_deg2(a_au, array_width_km)
}

/// Limiting magnitude at which a target accrues `events` occultations.
pub fn magnitude_for_events(
    events: f64,
    survey_years: f64,
    duty_cycle: f64,
    a_au: f64,
    array_width_km: f64,
) -> f64 {
    let at_18 = expected_events(survey_years, duty_cycle, 18.0, a_au, array_width_km);
    18.0 + (events / at_18).log10() / GAIA_SLOPE
}

/// How much fainter a body of fixed size and albedo is at `a_far` than at
/// `a_near` (mag), taking the distance to the observer equal to the
/// semi-major axis as Table 1 does: reflected flux goes as a⁻⁴.
pub fn fainter_by_mag(a_near_au: f64, a_far_au: f64) -> f64 {
    10.0 * (a_far_au / a_near_au).log10()
}

/// Fraction of events lost to a conflict when each needs one slot and the
/// load is `subscription` slots per slot available: e^(−f) − (1 − f),
/// Section 5.
pub fn fraction_lost(subscription: f64) -> f64 {
    (-subscription).exp() - (1.0 - subscription)
}

/// Linear size subtended by `mas` milli-arcseconds at `distance_au` (km).
pub fn subtended_km(mas: f64, distance_au: f64) -> f64 {
    (mas / 3.6e6).to_radians() * distance_au * AU_KM
}
