//! Reproduction of Siraj, Chyba & Tremaine (2026), "Measuring Apsidal
//! Clustering" (arXiv:2604.25990).
//!
//! The paper introduces a conditional-likelihood estimator for apsidal
//! (longitude-of-perihelion ϖ) clustering of the extreme trans-Neptunian
//! objects (ETNOs): each object's likelihood is conditioned on its measured
//! sky position, distance, a and e (2D, Eqs. 10-15) plus its orbital pole
//! (3D, Eqs. 20-25), so survey footprints cancel. Its headline, 2.7σ for the
//! 21-object SCT25 sample falling to 1.9σ for the 25-object SCT26 sample, is
//! the 3D column of Table 1.
//!
//! **This crate does not implement that estimator.** Its [`estimator`] is a
//! plain von Mises fit on ϖ alone with a likelihood-ratio significance (the
//! paper's Appendix A "naïve" likelihood), which ignores survey geometry:
//!
//! - **H1** — ϖ is drawn from a von Mises distribution
//!   f(ϖ | µ, κ) = exp(κ·cos(ϖ − µ)) / (2π·I₀(κ))
//!   with (µ, κ) fitted by maximum likelihood from the sample
//!   (µ = circular mean, κ = A⁻¹(R̄)).
//! - **H0** — ϖ is uniform on the circle, density 1/2π (κ = 0).
//!
//! The log-likelihood ratio Λ = ln L(H1) − ln L(H0) is converted to a
//! Gaussian-equivalent significance via Wilks' theorem with 2 degrees of
//! freedom (see [`sigma`]), not the paper's Z = sqrt(2 ΔlogL). The
//! conditional likelihood needs each object's sky direction and
//! heliocentric distance at observation, which neither the paper nor Siraj
//! et al. (2025a) prints, and the paper does not say at which epoch they
//! are taken.
//!
//! [`simple`] is the paper's own "simple method" (Sect. 6, the "Simple" row
//! of Table 1), and [`samples::sct25_varpi`] / [`samples::bb21_varpi`] are
//! the paper's SCT25 and BB21 samples read from the archived Siraj et al.
//! (2025a) Table 1. SCT26 cannot be assembled: two of its four additions
//! have no elements in this workspace.
//!
//! The seeded `stable_21` / `stable_25` samples are tuned synthetics that
//! show the dilution mechanism (the same statistic on a larger, less aligned
//! sample is less significant); they reproduce 2.7σ and 1.9σ by
//! construction.
//!
//! Circular summary statistics (circular mean, mean resultant length) and the
//! von Mises helpers (`bessel_i0`, `kappa_from_r_bar`) come from
//! `p9_core::analysis::circular`.

pub mod estimator;
pub mod samples;
pub mod significance;
pub mod simple;

pub use estimator::{log_likelihood_ratio, von_mises_fit, ApsidalFit};
pub use samples::{stable_21, stable_25};
pub use significance::{p_value_to_sigma, sigma};

/// Published apsidal-clustering significance for the stable n = 21 sample
/// (Siraj, Chyba & Tremaine 2026). Reference constant only.
pub const PUBLISHED_SIGMA_21: f64 = 2.7;

/// Published apsidal-clustering significance for the diluted n = 25 sample
/// (Siraj, Chyba & Tremaine 2026). Reference constant only.
pub const PUBLISHED_SIGMA_25: f64 = 1.9;
