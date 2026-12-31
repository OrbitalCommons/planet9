//! Meisner et al. (2018), "A 3pi Search for Planet Nine at 3.4 microns
//! with WISE and NEOWISE" (arXiv:1712.04950).
//!
//! The real tile selection replaces the old uniform Galactic-latitude band.
//! Shared core spherical polygons integrate the union of retained detector
//! tiles, counting overlap once: about 76.765% versus the paper's 76.3%
//! (previously 82.635%). The 0.465 percentage-point residual is retained;
//! exact sub-tile ownership/galaxy masks are unavailable. The published mask
//! flags are inputs, not a re-analysis of the 2MASS confusion cuts.
//! See data/README.md for source, area conventions and convergence.
//!
//! Thermal/reflected W1 emission and a uniform logistic depth remain reduced
//! forecasts, not a reproduction of spatial completeness, epoch linkage,
//! distance-dependent parallax smearing or atmospheric spectra. The paper's
//! quoted model-atmosphere brightness is a labelled scenario in the film.
pub mod detectability;
pub mod exclusion;
pub mod footprint;
pub mod sky;
pub mod survey_model;
pub mod thermal_model;
