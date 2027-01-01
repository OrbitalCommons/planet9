//! Reproduction of Pichierri & Batygin (2025)
//! "Measuring the Degree of Clustering and Diffusion of Trans-Neptunian Objects"
//! arXiv:2503.07146
//!
//! End-to-end pipeline (`pipeline::run_pipeline`): TNO clones sampled
//! from the Brown reference `p9_core::data::etno` table with assumed correlated (a, e)
//! draws → p9-core WHM integration (Neptune direct, Jupiter/Saturn/Uranus
//! via the orbit-averaged J2 field, optional Planet Nine) → semi-major-
//! axis diffusion from an MSD(τ) fit → three-class stability
//! classification → clustering statistics (small-n-corrected Rayleigh
//! test plus a seeded bias-resampling Monte Carlo against a documented
//! longitude-dependent selection weighting) → EM fit of a two-component
//! von Mises mixture. All results are computed; the paper's reported
//! numbers are kept only as labelled reference values.
//!
//! The corrected ten-object reference gives nine stable and one unstable
//! object in the default five-clone, 1 Myr run, with a retained mean of
//! 44.75 degrees (superseding ten stable and 52.3 degrees). This reduced
//! control is not the paper's full catalogue with measured uncertainties.
//!
//! Paper-reported values for comparison:
//! - Stable/metastable objects cluster at varpi* ~ 50 deg with sigma ~ 0.5 rad
//! - Unstable objects show bimodal distribution at ~25 deg and ~205 deg
//! - D_a,crit = 10^{-3} AU^2/yr for stability classification
//! - 25 clones per TNO, 4 Gyr integrations (reduced-scale smoke runs by
//!   default; the paper scale runs behind `#[ignore]`)

pub mod clone_generation;
pub mod clustering;
pub mod diffusion;
pub mod orbital_poles;
pub mod pipeline;
pub mod plots;
pub mod stability;
