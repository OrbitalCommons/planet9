//! Per-event measurement errors (Section 3.2, Section 4.2 and Appendix B).
//!
//! Three terms add in quadrature to the along-track uncertainty σ_x of an
//! occulter's centre of mass from one chord:
//!
//! * photon noise σ_γ, Eqs. (B8)-(B11), with the count-rate zero points of
//!   Eqs. (B12) and (B13);
//! * the Gaia position of the star, σ_G, from the ESA science-performance
//!   page the paper cites (footnote 4);
//! * shape noise σ_SN = 0.05 d_T (Table 1; Section 4.2.1 gives 0.1 (d_T/2)
//!   for one chord and 0.04 (d_T/2) for two or more).

use crate::array::fresnel_scale_m;
use crate::reference::{A_MBA_AU, V_PERP_M_S};
use p9_core::constants::AU_M;

/// Table 1: quantum efficiency η of atmosphere, telescope and detector.
pub const QUANTUM_EFFICIENCY: f64 = 0.5;
/// Eq. (B12): G magnitude of a star giving four counts per Fresnel time at
/// 2.6 AU through a 0.5 m telescope with η = 0.5.
pub const M_G_FOUR_COUNTS: f64 = 17.6;
/// Eq. (B13): G magnitude of a star whose count rate equals the dark-sky
/// rate at zenith in an aperture of radius 1 arcsec (Table 1: θ_ap = 1″).
pub const M_G_SKY_DARK: f64 = 19.6;
/// Fig. 2, the triangles marking n_b = n_⋆: G ≈ 19.2 at quarter Moon and
/// ≈ 18.25 at full Moon, read from the figure (±0.1 mag). The paper says
/// the Moon model is "specified in Appendix B", but the appendix gives only
/// the dark value; these two readings are all there is.
pub const M_G_SKY_QUARTER_MOON: f64 = 19.2;
pub const M_G_SKY_FULL_MOON: f64 = 18.25;
/// Table 1: shape noise is 0.05 d_T for one chord.
pub const SHAPE_NOISE_ONE_CHORD: f64 = 0.05;
/// Section 4.2.1: 0.04 (d_T / 2) for two or more chords.
pub const SHAPE_NOISE_MULTI_CHORD: f64 = 0.02;
/// Section 3.2: an occultation is detected if d_T > 4 σ_γ.
pub const DETECTION_RATIO: f64 = 4.0;
/// Table 1: default geometric albedo of an occulter.
pub const ALBEDO_DEFAULT: f64 = 0.10;
/// Section 4.1: albedo assigned to every Trojan (Fernández et al. 2009).
pub const ALBEDO_TROJAN: f64 = 0.12;
/// ESA Gaia science performance: σ_ϖ = T (40 + 800 z + 30 z²)^½ µas with
/// T = 0.527 for DR5, z = max(10^(0.4 (13 − 15)), 10^(0.4 (G − 15))).
pub const GAIA_DR5_FACTOR: f64 = 0.527;
/// The same page: position errors at the catalogue epoch are 0.80 σ_ϖ in
/// right ascension and 0.70 σ_ϖ in declination.
pub const GAIA_RA_OVER_PARALLAX: f64 = 0.80;
pub const GAIA_DEC_OVER_PARALLAX: f64 = 0.70;

/// Unocculted photodetection rate of a star of magnitude `m_g` (s⁻¹),
/// from the zero point of Eq. (B12): four counts in the 2.6 AU Fresnel
/// time at G = 17.6 for d = 0.5 m and η = 0.5, scaling as η d².
pub fn star_rate_hz(m_g: f64, telescope_m: f64) -> f64 {
    let t_f = fresnel_scale_m(A_MBA_AU) / V_PERP_M_S;
    4.0 / t_f
        * (telescope_m / 0.5).powi(2)
        * (QUANTUM_EFFICIENCY / 0.5)
        * 10.0_f64.powf(-0.4 * (m_g - M_G_FOUR_COUNTS))
}

/// Sky brightness in units of the dark zenith sky for a Moon of
/// illuminated fraction `phase` above the horizon: a linear interpolation
/// in flux through the three readings of Fig. 2.
pub fn moon_sky_factor(phase: f64) -> f64 {
    let quarter = 10.0_f64.powf(0.4 * (M_G_SKY_DARK - M_G_SKY_QUARTER_MOON));
    let full = 10.0_f64.powf(0.4 * (M_G_SKY_DARK - M_G_SKY_FULL_MOON));
    let p = phase.clamp(0.0, 1.0);
    if p < 0.5 {
        1.0 + (quarter - 1.0) * p / 0.5
    } else {
        quarter + (full - quarter) * (p - 0.5) / 0.5
    }
}

/// Section 4.2.2: sky counts grow linearly with airmass X, and the seeing
/// (hence the aperture radius) as X^(3/5), so the sky in the aperture goes
/// as X · X^(6/5).
pub fn airmass_sky_factor(airmass: f64) -> f64 {
    airmass.powf(2.2)
}

/// Sky count rate in the photometric aperture (s⁻¹); `sky_factor` is in
/// units of the dark zenith sky.
pub fn sky_rate_hz(telescope_m: f64, sky_factor: f64) -> f64 {
    sky_factor * star_rate_hz(M_G_SKY_DARK, telescope_m)
}

/// Eq. (5), Harris & Harris (1997): log d_T[km] = 3.1236 − 0.5 log q − 0.2 H.
pub fn diameter_km(h_mag: f64, albedo: f64) -> f64 {
    10.0_f64.powf(3.1236 - 0.5 * albedo.log10() - 0.2 * h_mag)
}

/// Eq. (5) inverted.
pub fn absolute_magnitude(diameter_km: f64, albedo: f64) -> f64 {
    (3.1236 - 0.5 * albedo.log10() - diameter_km.log10()) / 0.2
}

/// Apparent magnitude of a body of absolute magnitude `h_mag` at
/// heliocentric distance `r_au` and observer distance `delta_au`, at zero
/// phase angle.
pub fn apparent_magnitude(h_mag: f64, r_au: f64, delta_au: f64) -> f64 {
    h_mag + 5.0 * (r_au * delta_au).log10()
}

/// Photon-noise uncertainty of a chord midpoint (m), Eqs. (B8)-(B11).
///
/// `diameter_m` is the occulter, `fresnel_m` the Fresnel scale at its
/// distance, `v_perp_m_s` the shadow speed, `star_hz` the unocculted star
/// rate and `background_hz` everything else in the aperture.
pub fn sigma_photon_m(
    diameter_m: f64,
    fresnel_m: f64,
    v_perp_m_s: f64,
    star_hz: f64,
    background_hz: f64,
) -> f64 {
    let tau = fresnel_m / v_perp_m_s;
    let rho = diameter_m / (2.0 * fresnel_m);
    let b = background_hz / star_hz;
    // Eqs. (B8)-(B9).
    let m_b = (1.0 + rho * rho).min(1.8);
    let fisher = 0.77 * tau / (star_hz * tau).sqrt()
        * (1.0 + (0.35 / rho).powf(2.5))
        * (1.0 + m_b * b).sqrt();
    // Eq. (B10): the unresolved, geometric-shadow limit.
    let geometric = if b > 0.0 {
        let s = std::f64::consts::E / (1.0 + 1.0 / b).ln();
        (1.0 + s * s).sqrt() / star_hz
    } else {
        1.0 / star_hz
    };
    // Eq. (B11).
    v_perp_m_s / std::f64::consts::SQRT_2 * (1.1 * fisher).max(geometric)
}

/// Gaia DR5 parallax standard error (µas) at magnitude `m_g`.
pub fn gaia_dr5_parallax_uas(m_g: f64) -> f64 {
    let z = 10.0_f64
        .powf(0.4 * (13.0 - 15.0))
        .max(10.0_f64.powf(0.4 * (m_g - 15.0)));
    GAIA_DR5_FACTOR * (40.0 + 800.0 * z + 30.0 * z * z).sqrt()
}

/// Length subtended by `uas` micro-arcseconds at `distance_au` (m).
pub fn uas_to_m(uas: f64, distance_au: f64) -> f64 {
    (uas / 3.6e9).to_radians() * distance_au * AU_M
}

/// σ_G along the track (taken as right ascension) at `distance_au` (m).
/// This is the catalogue-epoch position error only: it is what the magenta
/// curve of Fig. 2 plots (23 m at G = 15 and 2.6 AU). Proper-motion errors
/// propagated to the survey epoch are not in the paper's curve.
pub fn sigma_gaia_along_m(m_g: f64, distance_au: f64) -> f64 {
    uas_to_m(
        GAIA_RA_OVER_PARALLAX * gaia_dr5_parallax_uas(m_g),
        distance_au,
    )
}

/// σ_G across the track (taken as declination) at `distance_au` (m).
pub fn sigma_gaia_cross_m(m_g: f64, distance_au: f64) -> f64 {
    uas_to_m(
        GAIA_DEC_OVER_PARALLAX * gaia_dr5_parallax_uas(m_g),
        distance_au,
    )
}
