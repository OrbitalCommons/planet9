//! Rice & Laughlin (2020), arXiv:2010.13791: TESS shift stacking.
//!
//! [`search`] executes the paper's integer-pixel coaddition and best-ever
//! maximum image on baseline-subtracted frames. Its Sector 18 grid follows
//! the inclusive endpoint limits in §4.4; §3.2.1 prints inconsistent strict
//! inequalities but quotes 748 operations. The controlled continuous-PSF
//! injection executes all 748 paths and recovers the injected displacement.
//! This replaces the legacy metric estimate 886.6686 as the ledger comparison.
//! A grid count is an implementation check, NOT an independent measurement
//! of survey depth, completeness, or recovery of the paper's candidates.
//!
//! No real TESS frames, polynomial/PCA baseline subtraction, source vetting,
//! or real-data completeness are reproduced. Two TNOs were recovered blindly;
//! TG422 was recovered only on its known path (§4.2.3 / Table 1).
//! [`tracks`] retains a generic continuous orbit-metric estimate using a
//! symmetric ±50 arcsec/day box; this is not the paper's rectangular grid.
//! [`depth`] retains an ideal sqrt(N) forecast. Its effective single-frame
//! depth is back-calibrated from the paper's V=21 sensitivity, not a prediction.
//! Nominal 27.4-day sector counts are not the masked exposure counts used in
//! the real search. These legacy forecasts cannot validate the survey depth.

pub mod depth;
pub mod search;
pub mod tess;
pub mod tracks;

/// Labelled reference numbers from Rice & Laughlin (2020) and the TESS mission
/// (for regression comparison only; every quantity used in tests is computed).
pub mod published {
    /// TESS single-FFI 5σ point-source limiting magnitude (~T 15). This is
    /// the naive catalog depth, NOT the per-frame information the paper's
    /// matched-filter search extracts — sizing the stack from it makes the
    /// paper's own 1–2-sector recoveries look like 20–600-sector co-adds.
    /// Use [`TESS_SINGLE_DEPTH_EFFECTIVE`] for the search's depth budget.
    pub const TESS_SINGLE_DEPTH: f64 = 15.0;

    /// Effective per-frame depth of the shift-stack search (same scale as
    /// the catalogued V magnitudes below), back-derived from the paper's own
    /// baseline sensitivity: V < 21 over ~one sector of FFIs means
    /// 21.0 − 1.25·log₁₀(1183) ≈ 17.15 per frame. One calibration constant,
    /// anchored to the paper's demonstrated performance rather than the 5σ
    /// catalog depth.
    pub const TESS_SINGLE_DEPTH_EFFECTIVE: f64 = 17.15;

    /// Bright end of the stacked-reach band Rice & Laughlin report (~T 19).
    pub const STACKED_REACH_FAINT: f64 = 19.0;

    /// Faint/deep end of the stacked-reach band (~T 21).
    pub const STACKED_REACH_DEEP: f64 = 21.0;

    /// Recovered TNO apparent magnitudes (validation targets).
    /// 90377 Sedna.
    pub const V_SEDNA: f64 = 20.64;
    /// 2015 BP519.
    pub const V_BP519: f64 = 21.81;
    /// 2007 TG422.
    pub const V_TG422: f64 = 22.32;

    /// Search sensitivity claimed: V < 21 for current distances d ≲ 150 au.
    pub const SENSITIVITY_V_LIMIT: f64 = 21.0;
    /// Distance (au) out to which that V<21 sensitivity holds.
    pub const SENSITIVITY_DISTANCE_AU: f64 = 150.0;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn end_to_end_tess_shift_stack_summary() {
        // One coherent pass: frames → stacked depth → trial tracks → P9 verdict.
        let frames = tess::frames_per_year();
        assert!(frames > 1.0e4);

        let depth = depth::stacked_depth(published::TESS_SINGLE_DEPTH_EFFECTIVE, frames);
        assert!(
            (22.0..22.8).contains(&depth),
            "year stacked depth = {depth:.2}"
        );

        let tracks = tracks::n_trial_tracks(tess::SECTORS_PER_YEAR);
        assert!(tracks.is_finite() && tracks > 0.0);

        // Nominal P9 is within the year-stack depth across its orbit; the
        // limiter is the searched distance range (d <= 150 au), not depth.
        let p9 = p9_core::types::P9Params::mcmc_2021();
        let m_at_a = depth::p9_apparent_magnitude_at(&p9, 0.4, p9.a);
        let m_aphelion = depth::p9_apparent_magnitude_at(&p9, 0.4, 500.0);
        assert!(depth::within_reach(m_at_a, depth));
        assert!(depth::within_reach(m_aphelion, depth));
        assert!(p9.a * (1.0 - p9.e) > published::SENSITIVITY_DISTANCE_AU);
    }
}
