//! Trilling, Bellm & Malhotra (2018), On the detectability of Planet X with
//! LSST, arXiv:1804.07713v2, https://arxiv.org/abs/1804.07713.
//!
//! Scope: analytic motion and coverage arithmetic, not a rerun of minion_1016.
//! Section 2.1 supplies 63% surveyed and 96.9% cadence success; their product
//! is compared with the stated 61% full-sky coverage. The two input fractions
//! are published measurements, not independently simulated here.
//! Section 2.2 gives 30-minute pairs, a 1 arcsec separation, and ~75 AU reach.
//! Figure 1 distinguishes circular-orbit motion from eccentric limits. We
//! compute both a reflex-only approximation and the prograde circular case:
//! the latter does NOT reproduce 75 AU at 2 arcsec/hour. No parameters are fit.
//! No injection/recovery, crowded-field losses or modern Rubin forecast is made.
use p9_core::constants::{GM_SUN, PC_AU};

pub fn searchable_sky_fraction(surveyed: f64, cadence_success: f64) -> f64 {
    surveyed * cadence_success
}
/// Opposition sky speed, accounting for Earth's and the body's circular velocities.
pub fn circular_motion_arcsec_hour(distance_au: f64) -> f64 {
    assert!(distance_au > 1.0);
    GM_SUN.sqrt() * (1.0 - distance_au.sqrt().recip()) / (distance_au - 1.0) * PC_AU / 24.0
}
/// Distant-body reflex-only limit, neglecting body motion and the 1 AU offset.
pub fn reflex_reach_au(separation_arcsec: f64, gap_hours: f64) -> f64 {
    GM_SUN.sqrt() * PC_AU / 24.0 * gap_hours / separation_arcsec
}
pub fn circular_reach_au(separation_arcsec: f64, gap_hours: f64) -> f64 {
    let (mut lo, mut hi) = (1.0001, 1e6);
    for _ in 0..80 {
        let mid = (lo + hi) / 2.0;
        if circular_motion_arcsec_hour(mid) * gap_hours > separation_arcsec {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}
