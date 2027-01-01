//! Reproduction of Belyakov, Bernardinelli & Brown (2022), arXiv:2203.07642.
//!
//! The primary model is `observed`: it propagates the original 100,000 BB21
//! input orbits through 63,853 real griz exposures, their measured logit
//! efficiencies, CCD-presence masks, and the public simulator's linking cuts.
//! No DES recovery labels or fitted usability factor enter this calculation.
//! Run `cargo run --release -p p9-2022-des --example observed_recovery`.
//!
//! Seed 2022: 11,694 field crossings (paper 11,709), 10,184 recoveries
//! (paper 10,187), 87.0874% recovery (paper 87.0%), and 5,043 additional
//! recoveries beyond the published ZTF prior (paper 5,032). The older
//! emulator/calibrated forecast gave 84% recovery and 3.2% extra exclusion.
//! Seeds 2022..2026 give 10,183..10,211 recoveries and 5,028..5,053 unique
//! DES detections; the original seed is unprinted. These small differences
//! are retained, not fitted away. The ZTF flags are an earlier observational
//! input, not independently reproduced ZTF outcomes.
//!
//! Two denominator/algorithm details matter: field crossings include chip
//! gaps (11,487 objects actually reach a CCD); and DESTNOSIM's paired-minimum
//! triplet filter is stricter than existence of any qualifying triplet.
//! Replacing the operational filter by the literal prose recovers 10,433
//! objects for the same draws. A regression test exposes that difference.
//!
//! Remaining approximations: mean CCD polygons (1.90 arcsec median and
//! 4.94 arcsec maximum coordinate RMS across exposures), Keplerian rather
//! than full planetary propagation, ERFA barycentric-Sun conversion, and
//! the rounded published orbital/physical inputs. The library
//! uses the October 2021 night-grouping convention; the August 2022 change
//! to 0.4 days recovers five fewer objects for seed 2022. All exposure fields
//! used here are unchanged from the October 2021 public metadata.
//! See data/README.md for provenance and the binary input layouts.
//!
//! `survey_model`, `recovery_analysis`, `color_models`, and `plots` retain
//! the legacy reduced forecast for downstream PS1/space-strategy consumers;
//! their calibrated regressions are NOT validation of the new reproduction.
//! The DES film export uses only the new exposure-level model. Alternative
//! surface-composition recoveries are not newly claimed as reproduced.

pub mod color_models;
pub mod observed;
pub mod plots;
pub mod recovery_analysis;
pub mod sky;
pub mod survey_model;
