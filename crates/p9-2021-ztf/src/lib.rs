//! Reproduction of Brown & Batygin (2021)
//! "A Search for Planet Nine Using the Zwicky Transient Facility Public Archive"
//! arXiv:2110.13117
//!
//! The legacy forecast replaces measured nightly selection with an aggregate
//! logistic/declination model and remains a miss. `depth_map` adds an independent
//! spatial-threshold diagnostic on the original input orbits, with held-out
//! object-level validation, but does not reproduce nightly recovery or linking.
//! See data/README.md for sources, limitations and the exact paper denominator.

pub mod depth_map;
pub mod detection_efficiency;
pub mod exclusion;
pub mod plots;
pub mod sky;
pub mod survey_model;
