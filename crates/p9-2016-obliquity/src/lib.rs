//! Reproduction of Bailey, Batygin & Brown (2016)
//! "Solar Obliquity Induced by Planet Nine"
//! arXiv:1607.03963
//!
//! Models the secular spin-orbit coupling between the solar spin axis,
//! the giant planet invariable plane, and an inclined Planet Nine orbit.
//! Solves for the mutual Planet Nine–giant-planet inclination needed for 6°.
//!
//! A former interface confused that angle with inclination to the total orbital
//! angular momentum including Planet Nine. The corrected film grid spans
//! 12.12–38.05°, versus the paper's *characteristic*, not bounding, 15–30°.
//! The nominal 10-Earth-mass, 700-AU, e=0.6, 30° mutual planet gives 2.875°.
//! The legacy 9.17–27.85° and 3.13° values are superseded. The vector model
//! differs from the paper's truncated Hamiltonian by up to 0.57° on 14 tested
//! cells after the convention correction. See reports/numerics/obliquity/README.md
//! for the independent equation check and explicit solar-spin assumption.

pub mod parameter_survey;
pub mod plots;
pub mod secular_hamiltonian;
pub mod solar_model;
