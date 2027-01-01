//! Socas-Navarro (2023; first posted 2022), A candidate location for Planet
//! Nine from an interstellar meteoroid: The messenger hypothesis,
//! arXiv:2205.07675v4, https://arxiv.org/abs/2205.07675.
//!
//! Section 2 gives heliocentric impact speed ~60 km/s and full N-body travel
//! times of 32/65 yr from 300/600 AU. We independently integrate the radial
//! two-body energy equation backwards from r=1 AU: dr/dt=sqrt(v1^2+
//! 2 GM_sun(1/r-1)). The reduced model omits angular momentum, Earth/Moon
//! scattering and atmospheric deceleration; it cannot reproduce the radiant
//! RA=53.0+/-4.3, Dec=9.2+/-1.3 deg or validate an association with Planet Nine.
//! Section 3 derives 12% isotropic incidence within 7 degrees of ecliptic,
//! P(i < 7°) = sin 7° (repeated in Section 4);
//! we integrate solid-angle area, not a posterior odds of the hypothesis.
use p9_core::constants::{DEG2RAD, GM_SUN, KMS_TO_AUDAY, YEAR_DAYS};
/// Midpoint quadrature of the positive outbound time (same magnitude inbound).
pub fn flight_time_years(distance_au: f64, speed_at_one_au_kms: f64, steps: usize) -> f64 {
    assert!(distance_au > 1.0 && steps > 0);
    let v = speed_at_one_au_kms * KMS_TO_AUDAY;
    assert!(
        v * v > 2.0 * GM_SUN,
        "model requires an unbound radial orbit"
    );
    let dr = (distance_au - 1.0) / steps as f64;
    (0..steps)
        .map(|i| {
            let r = 1.0 + (i as f64 + 0.5) * dr;
            dr / (v * v + 2.0 * GM_SUN * (1.0 / r - 1.0)).sqrt()
        })
        .sum::<f64>()
        / YEAR_DAYS
}
pub fn isotropic_band_probability(latitude_deg: f64) -> f64 {
    (latitude_deg * DEG2RAD).sin()
}
