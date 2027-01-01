//! Reproduction of Geringer-Sameth, Golovich & Iwabuchi (2025),
//! "Multi-year stacking searches for solar system bodies" (arXiv:2509.25428).
//!
//! The paper extends digital tracking ("shift-and-stack") to full-sky,
//! multi-year surveys. Three pieces of its method are reproduced here from
//! first principles:
//!
//! - [`p9_core::analysis::stacking::matched_filter`] — the matched-filter stack: co-adding N background-
//!   limited frames along the correct track grows the signal-to-noise as √N
//!   (limiting magnitude as 1.25·log₁₀N), turning a ~20.5-mag single ZTF
//!   exposure into a mid-20s effective depth under ideal independent noise.
//! - [`p9_core::analysis::stacking::orbit_metric`] — the heart of the paper: a trial orbit that misses the
//!   true track loses SNR *quadratically* in the parameter error, defining a
//!   Fisher **metric** on orbit space. The metric sets the grid spacing (and
//!   hence the **number of trial orbits**) needed to keep the SNR loss below a
//!   chosen tolerance. A longer baseline sharpens the metric (finer rate
//!   resolution) — which is exactly why a multi-year search needs *billions* of
//!   trial orbits.
//! - [`significance`] — the look-elsewhere penalty: searching N_trials orbits
//!   raises the per-trial detection threshold to ≈ √(2 ln N_trials) σ. The
//!   payoff/cost asymmetry is the headline: the stacking gain is several
//!   magnitudes while the billions-of-trials penalty costs only a few tenths of
//!   a magnitude.
//!
//! Primitive identities and fixed-sample geometry are tested; the paper's headline
//! claims (ZTF: thousands of images over six years and billions of trial orbits)
//! are kept as labelled reference constants. The 27th-magnitude forecast
//! belongs to one night of dense Rubin observations, not ZTF.
//!
//! [`metadata`] adds actual public ZTF science-image observing histories for
//! a seeded sample of original BB21 survivors. Its weighted-depth forecast
//! uses real epochs and WCS intersections, with sampling uncertainty, but
//! does not reproduce the paper's difference-image pixel-noise calculation.

pub mod metadata;
pub mod significance;

/// Labelled reference numbers from the paper (for regression comparison only;
/// every quantity used in tests is computed, not taken from here).
pub mod published {
    use p9_core::constants::YEAR_DAYS;
    use p9_core::units::{days, Time};

    /// Illustrative single-image depth for the ideal equal-noise scaling;
    /// the metadata forecast uses each exposure's own measured limit.
    pub const ZTF_SINGLE_DEPTH: f64 = 20.5;
    /// Section VIII.2: dense Rubin observations in a single night, not ZTF.
    pub const RUBIN_ONE_NIGHT_DEPTH: f64 = 27.0;
    /// Order of magnitude of trial orbits in the multi-year ZTF search.
    pub const TRIAL_ORBITS_ORDER: f64 = 1.0e9;
    /// Survey baseline of the ZTF validation (six years).
    pub const ZTF_BASELINE_YEARS: f64 = 6.0;

    /// [`ZTF_BASELINE_YEARS`] as a dimension-checked [`Time`].
    pub fn ztf_baseline() -> Time {
        days(ZTF_BASELINE_YEARS * YEAR_DAYS)
    }
}

#[cfg(test)]
mod tests {
    use crate::published::{ztf_baseline, ZTF_BASELINE_YEARS};
    use approx::assert_relative_eq;
    use p9_core::constants::YEAR_DAYS;
    use uom::si::time::day;

    #[test]
    fn ztf_baseline_matches_f64() {
        assert_relative_eq!(
            ztf_baseline().get::<day>(),
            ZTF_BASELINE_YEARS * YEAR_DAYS,
            epsilon = 1e-9
        );
    }
}
