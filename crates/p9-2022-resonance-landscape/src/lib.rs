//! Reproduction of Volk & Malhotra (2022), "Orbital dynamics landscape near
//! the most distant known trans-Neptunian objects", ApJ (arXiv:2208.02248).
//!
//! The paper maps the phase space around 23 objects with q > 38 AU and
//! a > 150 AU under the four giant planets, to see which of them could sit in
//! a mean-motion resonance with Neptune.
//!
//! # Published numbers
//!
//! * Abstract and Sec. 5: 11 of the 23 are consistent with stable libration in
//!   a Neptune resonance; 5 are ruled out as currently resonant; only 3 (Sedna,
//!   2012 VP113, 2015 KG163) are in regions not appreciably affected.
//! * Abstract: 148209 overlaps the 20:1 resonance and 474640 the 36:1.
//! * Sec. 3.2: the five ruled out are 506479, 496315, 505478, 2016 SD106 and
//!   2015 RX245, mostly by their phase from Neptune rather than by a.

pub mod integrate;
pub mod phase;
pub mod sample;
