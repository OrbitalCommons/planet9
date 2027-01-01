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
//!
//! # What reproduces
//!
//! The paper maps a against the phase psi and compares by eye. This crate
//! instead starts 61 clones per object across 3 sigma in a, at the observed
//! psi, and asks which stay locked in an N:1, N:2 or N:3 resonance for 1000
//! resonant cycles, the paper's threshold for a stable zone.
//!
//! * All five ruled-out objects and all three unaffected ones hold none.
//! * 148209 is held in 20:1 and 474640 in 36:1.
//! * Every object the paper lists as possibly resonant is held by at least one
//!   clone. Sec. 3.2 names eleven and treats 148209 separately, which makes
//!   twelve; the abstract and Sec. 5 say eleven in all. The crate finds twelve,
//!   plus one clone of 2013 RA109, whose psi "only marginally overlaps the
//!   stable islands" according to Sec. 3.2.
//!
//! Sec. 4.2 finds that resonances make the expected number of detections vary
//! with longitude of perihelion by about 5% for all 23 objects and 9% for the 9
//! shared with Brown & Batygin (2021), too little to explain the observed
//! clustering. The crate agrees that the effect is a few percent but finds it
//! smaller: 3.1% and 6.8% with the paper's 300 clones per object, over 4 Myr
//! instead of 40 (2.8% and 6.0% with 64 clones). The bin width, which the paper
//! does not give, changes these by at most 0.3% between 10 and 30 degrees. This
//! carries Neptune back to the date of each perihelion passage. The printed
//! relation, M = psi + lambda_N - varpi, gives 12-19% if psi is taken at
//! perihelion and lambda_N today; see [`longitude::Epoch`].
//!
//! The maps themselves are not reproduced.

pub mod integrate;
pub mod longitude;
pub mod phase;
pub mod sample;
