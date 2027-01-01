//! Fienga et al. (2016), Cassini constraints on Planet Nine (arXiv:1602.06116).
//!
//! The paper's global INPOP15b adjustment favours true anomaly 117.8 degrees
//! (+11/-10). Its full adjustment and original residual series are unavailable.
//!
//! [`observed`] integrates independent first-order Earth/Saturn responses at
//! the 623 public INPOP19a normal-point epochs, using DE421 geometry, and fits
//! 12 initial-state corrections plus a range bias. This later reduction gives
//! 119 degrees with equal point weights, 120 with equal group weights, and
//! 102 when restricted to epochs through 2014.4. These are conditional
//! diagnostics, not a reproduction of the original INPOP inference. No
//! per-point uncertainties are supplied, so RMS is not a calibrated likelihood.
//!
//! [`perturbation`] preserves the legacy quasi-static geometric proxy (135.5
//! degrees). Its minimum is not a data fit or a measured exclusion. The
//! observed-data calculation supersedes it as the film's contextual result.
//!
//! See `data/README.md` for source checksums, solver validation, nuisance
//! projection, assumptions and the distinction between two-way range residuals
//! and the JPL raw round-trip light times, which are not used as residuals.

pub mod observed;
pub mod perturbation;

/// Published reference values from Fienga et al. (2016), kept as labelled
/// constants (NOT used to derive any computed quantity). The favored-ν zone and
/// the Brown & Batygin reference orbit live in
/// [`p9_core::data::ephemeris_constraint`].
pub mod published {
    use p9_core::units::{au, Length};

    /// Approximate P9 heliocentric distance at the preferred true anomaly (AU).
    pub const PREFERRED_HELIO_DISTANCE_AU: f64 = 600.0;

    /// [`PREFERRED_HELIO_DISTANCE_AU`] as a typed [`Length`].
    pub fn preferred_helio_distance() -> Length {
        au(PREFERRED_HELIO_DISTANCE_AU)
    }
}

pub use perturbation::{
    differential_acceleration, favored_true_anomaly, prefit_amplitude,
    range_perturbation_amplitude, range_perturbation_curve, RangePerturbationCurve,
};
