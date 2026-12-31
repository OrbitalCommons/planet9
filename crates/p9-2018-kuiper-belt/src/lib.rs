//! Reproduction of Khain, Batygin & Brown (2018)
//! "The Generation of the Distant Kuiper Belt by Planet Nine
//! from an Initially Broad Perihelion Distribution"
//! arXiv:1804.11281
//!
//! Compares narrow vs broad initial perihelion distributions to show that
//! only a broad distribution (q up to ~300 AU) produces both aligned and
//! anti-aligned populations — the bimodal structure observed in the real
//! distant Kuiper Belt.
//!
//! Planet Nine parameters: a₉ = 700 AU, e₉ = 0.6, i₉ = 0°, m₉ = 10 M_Earth.
//!
//! Integration uses the Mercury6-style hybrid stepper (WHM + Bulirsch-Stoer
//! for Neptune encounters) with the J2-averaged Jupiter+Saturn+Uranus field
//! and direct Neptune + Planet Nine; the full 4 Gyr paper-scale run sits
//! behind an `#[ignore]`d test. Alignment is classified from the Δϖ(t)
//! snapshot series, not a single snapshot.
//!
//! # Integration status
//!
//! The 400-particle, 4 Gyr narrow run has not been run on the depth-20 core.
//! Its 100,000-step prefix took 29.29 s, implying about 39.6 h at initial
//! throughput (later losses can change this estimate). No completed full-scale
//! result was found in the reviewed git history or documentation. The film's
//! result row is a geometric safe-perihelion bound, not a simulated population
//! peak; its 4 Gyr survivor fractions are explicitly published values.
//! See reports/numerics/hybrid-paper-scale-audit.md.

pub mod plots;
pub mod population_analysis;
pub mod simulation;
