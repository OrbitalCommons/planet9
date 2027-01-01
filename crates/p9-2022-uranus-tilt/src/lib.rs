//! Lu & Laughlin (2022), "Tilting Uranus via Spin-Orbit Resonance with Planet Nine".
//!
//! [`migration`] independently evolves the five interacting planets, migrates
//! Planet Nine and integrates the spin torque from the resulting Uranus orbit.
//! It uses numerical parameter facts from the authors' unlicensed repository,
//! not their code. Its explicit setup/solver differences and incomplete runs
//! are documented in `data/README.md`. No partial maximum is represented as
//! the paper's selected stable 100 Myr realization.
//!
//! [`resonance_capture`] remains the legacy prescribed Colombo-top sweep;
//! its ~87-degree peak is superseded as the headline comparison, not evidence
//! of a physical 90-degree bound. [`cassini`] and [`spin_axis`] provide the
//! equilibrium geometry and present-day precession calculation.

pub mod cassini;
pub mod migration;
pub mod resonance_capture;
pub mod spin_axis;

use p9_core::units::{degrees, Angle};

/// Uranus' observed obliquity (deg). IAU value; the paper's target is 98°.
pub const URANUS_OBLIQUITY_DEG: f64 = 97.77;

/// Uranus' observed obliquity as a typed [`Angle`].
pub fn uranus_obliquity() -> Angle {
    degrees(URANUS_OBLIQUITY_DEG)
}

/// Lu & Laughlin (2022) headline spin-axis precession constant for Uranus
/// today (arcsec/yr). Reference label only; [`spin_axis::alpha_typed`]
/// computes it.
pub const ALPHA_PRESENT_ARCSEC_PER_YR: f64 = 0.045;

#[cfg(test)]
mod typed_tests {
    use super::*;
    use approx::assert_relative_eq;
    use p9_core::constants::DEG2RAD;
    use uom::si::angle::radian;

    #[test]
    fn obliquity_typed_matches_rad() {
        assert_relative_eq!(
            uranus_obliquity().get::<radian>(),
            URANUS_OBLIQUITY_DEG * DEG2RAD,
            epsilon = 1e-12
        );
    }
}
