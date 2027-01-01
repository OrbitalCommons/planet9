//! Reproduction of Khain, Becker & Adams (2020),
//! "The Resonance Hopping Effect in the Neptune-Planet Nine System"
//! (resonance hopping II; arXiv:2010.02234).
//!
//! Headline: distant trans-Neptunian objects sort into dynamical CLASSES —
//! resonant (stuck in a single Planet Nine mean-motion resonance),
//! metastable / hopping (transiently sticking to a sequence of P9 resonances
//! and abruptly transitioning between commensurabilities), and
//! detached / scattering (not bound to any resonance). Resonance *sticking*
//! is most common near low-order n:1 resonances, where the resonances are
//! well separated; resonance *hopping* dominates where neighbouring P9
//! resonances overlap (Chirikov K ≳ 1), which happens at larger semimajor
//! axis because the n:1 resonance spacing collapses there.
//!
//! What this crate computes (no hard-coded answers): a seeded synthetic
//! distant-TNO population in semimajor axis, each object classified by
//!   (a) proximity to the nearest P9 n:1 / n:2 resonance, and
//!   (b) whether the neighbouring resonances OVERLAP (resonance-overlap K).
//!
//! The overlap machinery is LOCAL to this crate: a labelled pendulum
//! half-width δa = a·C·√μ·e^{order/2} (`classification::resonance_half_width`,
//! width_coeff an O(1) model constant) over the dense P9 commensurability
//! spectrum. It shares the Chirikov √μ mass scaling with the BMN21-anchored
//! `p9_core::analysis::resonance` (cross-pinned in the tests) but NOT the
//! absolute normalization — the core covers Neptune's 2:j chain, not the P9
//! n:1/n:2 chain — so only the *trends* (K rising toward P9, hopping fraction
//! rising with a) are load-bearing, never absolute K values. (A previous
//! version claimed to reuse a resonance catalog / `identify_resonance`
//! machinery from `p9-2018-resonance` that this crate never depended on.)
//!
//! It then reports the fraction of the population in each class and shows
//! that the hopping fraction RISES with semimajor axis (more overlap), while
//! clean resonant sticking dominates at smaller a.
//!
//! Separately, [`scattering`] reruns the paper's Neptune-scattering
//! experiment (Sect. 3.2: four giant planets, no Planet Nine, 100 particles,
//! 500 orbits) with the p9-core integrator. At a = 500 AU, q = 50 AU it gives
//! Δa/a = 0.0022 (barycentric a) against the paper's 0.008.

pub mod classification;
pub mod population;
pub mod published;
pub mod scattering;

pub use classification::{
    classify, resonance_overlap_k, Class, Classification, ResonanceLandscape,
};
pub use population::{class_fractions, synthetic_population, ClassFractions, Tno};
