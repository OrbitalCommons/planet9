//! Reproduction of Brown, Holman & Batygin (2024)
//! "A Pan-STARRS1 Search for Planet Nine"
//! arXiv:2401.17977
//!
//! Extends the Planet Nine survey exclusion using the Pan-STARRS1 (PS1)
//! data set. PS1 adds depth (V~21.5) and sky coverage complementary to
//! ZTF and DES. The paper reports approximately 78% cumulative exclusion.
//! The original-population audit predicts 81.75% using published earlier-survey
//! outcomes and a calibrated PS1 proxy; this remains a miss, not a reproduced
//! nightly search. See data/README.md for the paper/archive count discrepancy.

pub mod combined_exclusion;
pub mod detection_pipeline;
pub mod plots;
pub mod survey_model;

pub mod population_audit;
