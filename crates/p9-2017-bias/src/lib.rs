//! Reproduction of Brown (2017), arXiv:1706.04175.
//!
//! `paper_statistic` implements Section IV's two-group circular-gap statistic
//! and the fixed-parent-omega/sign-mirrored null of Section III. The default
//! analytic mask gives p_gap=0.013248 (1M trials, seed 42), versus the paper's
//! 0.012. It remains DIFFERS, not a reproduction of the historical survey null.
//!
//! The 1,248-discovery catalogue and exact parent fits are missing. The mask's
//! longitude/latitude parameters are inherited unchanged; REPRODUCTION_NOTES
//! records their earlier tuning to a different joint-Rayleigh statistic.
//! This correction does not retune them or promote an accidental agreement.
//! `clustering_test` retains that joint-Rayleigh control, not the paper's test.
//! See README.md for the statistic audit, comparisons and missing inputs.

pub mod bias_function;
pub mod clustering_test;
pub mod kbo_sample;
pub mod paper_statistic;
pub mod plots;
