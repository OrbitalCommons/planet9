//! Reproduction of Rowan-Robinson (2022),
//! "A search for Planet 9 in the IRAS data" (arXiv:2111.03831).
//!
//! Rowan-Robinson re-analysed the 1983 IRAS far-infrared (60/100 µm)
//! all-sky data, looking for the signature of a slow-moving solar-system
//! body: an unidentified 60 µm point source whose detections appear on some
//! of IRAS's hours-confirmed (HCON) passes but not all, plus an associated
//! single-HCON source from the Reject File offset by a few arcmin (the
//! body's motion between passes). After examining several hundred candidate
//! associations, **one** candidate survives the HCON detection/non-detection
//! pattern. A fitted orbit gives a heliocentric distance of **225 ± 15 AU**
//! and a mass of **3–5 Earth masses** — a *close*, *low-mass* Planet Nine,
//! quite different from the canonical 5–10 M⊕ at 400–800 AU.
//!
//! The candidate is explicitly *tentative*: it is a single survivor out of
//! hundreds of chance associations, near the IRAS detection limit, and the
//! paper calls for dynamical checks and a follow-up optical/NIR search in a
//! 2.5–4° annulus around the 1983 position before any claim of detection.
//!
//! # What this crate computes (no hard-coded answers)
//!
//! From the candidate's far-IR flux and an assumed effective temperature we
//! invert the blackbody + inverse-square law to recover the implied
//! distance conditional on that thermal model, not the paper’s astrometric
//! orbit-fit distance of 225 ± 15 AU. The forward
//! direction (flux from distance) reuses
//! [`p9_2025_iras_akari::thermal_model::P9ThermalParams`] verbatim — the
//! same Planck function, the same Neptune-anchored mass-radius relation from
//! [`p9_core::analysis::photometry::mass_radius_neptunian`] — so the two
//! sibling IRAS crates share one thermal model.
//!
//! - [`distance::implied_distance_au`] inverts `F_ν = π B_ν(T) (R/d)²` for
//!   `d`, given a flux, temperature and mass.
//! - [`distance::CandidateInversion`] bundles the implied distance with the
//!   cross-check flux a P9 at that distance would emit in each IRAS band.
//! - [`astrometry::fit_orbit`] redoes the paper's Sect. 6.5 orbit fit
//!   (parallactic ellipse plus linear drift) on the Table 1 positions: 233 AU,
//!   68% interval 192.5-247 AU, against the published 225 ± 15 AU.
//! - [`chance::chance_alignment_probability`] estimates the probability that
//!   a single-HCON association arises by chance given the IRAS source
//!   surface density.
//!
//! # Reference values
//!
//! The paper publishes the fitted distance (225 ± 15 AU) and mass range
//! (3–5 Earth masses), and explicitly gives a 0.57 Jy candidate flux in
//! Section 6.5 / Figure 9. At that observed flux, our assumed 4-Earth-mass,
//! 40 K blackbody implies 176.8 AU. This is a different estimator, not a
//! failed reproduction of the astrometric fit.
//!
//! [`REF_CANDIDATE`]'s 0.352 Jy is a back-derived model input retained only
//! for round-trip tests at 225 AU; it is not the observed candidate flux.
//! Source: <https://arxiv.org/html/2111.03831v2#S6.SS5>.

pub mod astrometry;
pub mod chance;
pub mod distance;

use p9_core::units::{au, earth_masses, Length, Mass};

/// Labelled reference quantities for the surviving IRAS candidate from
/// Rowan-Robinson (2022). The distance and mass are the paper's *fitted*
/// values; the flux and temperature are the self-consistent inputs that
/// reproduce them under the blackbody + inverse-square model (see module
/// docs — the paper does not publish an explicit flux).
#[derive(Debug, Clone, Copy)]
pub struct CandidateReference {
    /// Fitted heliocentric distance (AU). Published: 225 ± 15 AU.
    pub distance_au: f64,
    /// 1-σ distance uncertainty (AU). Published: ±15 AU.
    pub distance_err_au: f64,
    /// Fitted mass midpoint (Earth masses). Published range: 3–5 M⊕.
    pub mass_earth: f64,
    /// Lower / upper fitted mass (Earth masses).
    pub mass_lo_earth: f64,
    pub mass_hi_earth: f64,
    /// Assumed effective temperature (K) of the cold, internally-heated
    /// few-Earth-mass body. Not published; chosen in the cold-ice-giant
    /// range and consistent with the fitted distance.
    pub t_eff_k: f64,
    /// 60 µm flux density (Jy) consistent with the fitted distance/mass at
    /// `t_eff_k`. Back-derived, not published — see module docs.
    pub flux_60um_jy: f64,
    /// 100 µm flux density (Jy), likewise back-derived.
    pub flux_100um_jy: f64,
}

/// The surviving Rowan-Robinson (2022) candidate.
///
/// Distance and mass are the paper's headline fitted values. The flux/
/// temperature pair is the self-consistent input under this crate's model
/// (4 M⊕, 40 K → 225 AU at F₆₀ ≈ 0.35 Jy), labelled as back-derived.
pub const REF_CANDIDATE: CandidateReference = CandidateReference {
    distance_au: 225.0,
    distance_err_au: 15.0,
    mass_earth: 4.0,
    mass_lo_earth: 3.0,
    mass_hi_earth: 5.0,
    t_eff_k: 40.0,
    flux_60um_jy: 0.352,
    flux_100um_jy: 0.858,
};

impl CandidateReference {
    /// Fitted heliocentric distance as a typed [`Length`].
    pub fn distance(&self) -> Length {
        au(self.distance_au)
    }
    /// 1-σ distance uncertainty as a typed [`Length`].
    pub fn distance_err(&self) -> Length {
        au(self.distance_err_au)
    }
    /// Fitted mass midpoint as a typed [`Mass`].
    pub fn mass(&self) -> Mass {
        earth_masses(self.mass_earth)
    }
    /// Lower fitted mass as a typed [`Mass`].
    pub fn mass_lo(&self) -> Mass {
        earth_masses(self.mass_lo_earth)
    }
    /// Upper fitted mass as a typed [`Mass`].
    pub fn mass_hi(&self) -> Mass {
        earth_masses(self.mass_hi_earth)
    }
}

/// IRAS 60 µm wavelength in metres.
pub const LAMBDA_60UM_M: f64 = 60.0e-6;
/// IRAS 100 µm wavelength in metres.
pub const LAMBDA_100UM_M: f64 = 100.0e-6;

#[cfg(test)]
mod typed_tests {
    use super::*;
    use approx::assert_relative_eq;
    use uom::si::length::astronomical_unit;
    use uom::si::mass::kilogram;

    #[test]
    fn candidate_reference_typed_accessors_match_f64() {
        let c = REF_CANDIDATE;
        assert_relative_eq!(
            c.distance().get::<astronomical_unit>(),
            c.distance_au,
            epsilon = 1e-12
        );
        assert_relative_eq!(
            c.distance_err().get::<astronomical_unit>(),
            c.distance_err_au,
            epsilon = 1e-12
        );
        assert_relative_eq!(
            c.mass().get::<kilogram>(),
            earth_masses(c.mass_earth).get::<kilogram>(),
            epsilon = 1.0
        );
        assert_relative_eq!(
            c.mass_lo().get::<kilogram>(),
            earth_masses(c.mass_lo_earth).get::<kilogram>(),
            epsilon = 1.0
        );
        assert_relative_eq!(
            c.mass_hi().get::<kilogram>(),
            earth_masses(c.mass_hi_earth).get::<kilogram>(),
            epsilon = 1.0
        );
    }
}
