//! Reflected-light photometry of the mini-Neptune endpoints (Russell & White
//! 2025), built directly on `p9_core::analysis::photometry`.
//!
//! For each composition endpoint ([`crate::composition::Composition`]) this
//! computes the absolute magnitude H from the radius and geometric albedo, then
//! the apparent V magnitude at the paper's Planet Nine aphelion,
//! [`APHELION_AU`].
//!
//! H is the IAU reflected-light absolute magnitude
//!   H = 5 log10( 1329 km / (√p · D_km) ),  D = 2R,
//! and the apparent magnitude follows the 1/(r²Δ²) reflected-sunlight law
//!   m = H + 5 log10(r·Δ),  Δ = r − 1 AU (opposition),
//! both supplied unmodified by p9-core.

use p9_core::analysis::photometry::{absolute_magnitude, apparent_magnitude, opposition_delta};
use p9_core::constants::EARTH_RADIUS_KM;

use crate::composition::Composition;

/// Planet Nine's aphelion in Reference Population 3.0 (Brown et al. 2024),
/// 630 (+290/−170) au. The paper places the planet there for its apparent
/// magnitudes (Sect. 5, "We therefore use the aphelion location of 630 au";
/// Table 5). An input, not a fitted value.
pub const APHELION_AU: f64 = 630.0;

/// Absolute magnitude H (V band) of a composition endpoint, via p9-core's
/// reflected-light absolute-magnitude law.
pub fn absolute_h(comp: &Composition) -> f64 {
    let radius_km = comp.radius_earth * EARTH_RADIUS_KM;
    absolute_magnitude(radius_km, comp.albedo)
}

/// Apparent V magnitude of a composition endpoint at heliocentric distance
/// `distance_au`, observed at opposition (Δ = r − 1 AU), via p9-core's
/// reflected-sunlight distance law.
pub fn apparent_v(comp: &Composition, distance_au: f64) -> f64 {
    let h = absolute_h(comp);
    apparent_magnitude(h, distance_au, opposition_delta(distance_au))
}

/// Apparent V magnitude of a composition endpoint at the aphelion,
/// [`APHELION_AU`].
pub fn apparent_v_aphelion(comp: &Composition) -> f64 {
    apparent_v(comp, APHELION_AU)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::composition::{LARGE_COLD, SMALL_WARM};

    #[test]
    fn absolute_h_reproduces_published_range() {
        // Faint end: 2.0 R⊕, p = 0.33 → H ≈ −5.2.
        let h_faint = absolute_h(&SMALL_WARM);
        assert!(
            (h_faint - (-5.2)).abs() < 0.1,
            "H(small/warm) = {h_faint:.3}"
        );
        // Bright end: 2.6 R⊕, p = 0.47 → H ≈ −6.1.
        let h_bright = absolute_h(&LARGE_COLD);
        assert!(
            (h_bright - (-6.1)).abs() < 0.15,
            "H(large/cold) = {h_bright:.3}"
        );
        // Larger/colder is the brighter (more negative H) endpoint.
        assert!(h_bright < h_faint);
    }

    #[test]
    fn apparent_v_brackets_published_band() {
        // The paper's own arithmetic (Table 5): m = H + 5 log10(r·Δ) at its
        // 630 au aphelion. A consistency check, not a reproduction.
        let m_bright = apparent_v_aphelion(&LARGE_COLD);
        let m_faint = apparent_v_aphelion(&SMALL_WARM);
        assert!((m_bright - 21.9).abs() < 0.3, "m(bright) = {m_bright:.3}");
        assert!((m_faint - 22.7).abs() < 0.3, "m(faint) = {m_faint:.3}");
        // Brighter absolute magnitude ⇒ brighter (smaller) apparent magnitude.
        assert!(m_bright < m_faint);
    }

    #[test]
    fn reflected_light_scaling_holds() {
        // Doubling the distance dims by ~10 log10(2) ≈ 3.01 mag.
        let m = apparent_v(&LARGE_COLD, 630.0);
        let m2 = apparent_v(&LARGE_COLD, 1260.0);
        assert!((m2 - m - 3.01).abs() < 0.05, "Δm = {:.3}", m2 - m);
    }
}
