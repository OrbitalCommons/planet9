//! Reproduction of Khain, Becker, Adams, Gerdes et al. (DES Collaboration,
//! 2018), "Dynamical Analysis of Three Distant Trans-Neptunian Objects with
//! Similar Orbits" (arXiv:1810.10084).
//!
//! The paper reports two DES discoveries, 2016 QV89 and 2016 QU89, whose
//! orbits resemble that of 2013 UH15 (a ≈ 172 AU, e ≈ 0.77), measures how
//! unusual the "triplet" is against control populations with a scaled
//! orbital-element distance, and integrates clones with Mercury6 to study
//! their diffusion and resonances.
//!
//! # Headline numbers reproduced
//!
//! - **Table 1**: perihelion and aphelion of each object follow from its
//!   (a, e): q = 35.0 / 39.95 / 35.249 AU and Q = 312 / 303.45 / 307.63 AU
//!   for 2013 UH15 / 2016 QV89 / 2016 QU89 ([`elements`]).
//! - **Abstract**: "(i, ω, Ω) vary by 6, 15, and 49 deg" between the three
//!   objects. This is the mean pairwise separation (the paper does not name
//!   the statistic; the mean of the three pairwise differences is what
//!   reproduces it). **Section 5 [1]**: the same angles "fall within ranges
//!   of 9, 20, and ∼70 degrees" (largest pairwise separation).
//! - **Section 2.2 / 5 [1]**: (a, e) "varying by less than about 2 percent".
//! - **Section 2.2**: at albedo 10% the sizes are 280, 110 and 120 km for
//!   QV89, QU89 and UH15, and the two smaller objects "have about 15% the
//!   mass" of QV89. Per object we get 6% and 8%; their sum is 14%, so the
//!   15% is read as the combined mass of the two.
//! - **Section 4.1**: the 2:27 Neptune commensurability "corresponds to a
//!   semi-major axis of about a = 170 AU".
//! - **Section 4.2.1**: the anti-aligned test Planet Nine (a9 = 315 AU,
//!   e9 = 0.5) has "q9 ∼ 150 AU". As a consistency check (no number in the
//!   paper), its 5:2 resonance (Figure 13, a 2016 QV89 clone) sits at
//!   171 AU, next to QV89's 171.70 AU.
//! - **Section 3.2, Eq. (1)**: 1137 of 125,000 random triplets (0.9096%)
//!   drawn from the de la Fuente Marcos et al. (2017) uniform population
//!   (150 < a < 800 AU, 0.7 < e < 0.95, i < 55°, 30 < q < 90 AU) are more
//!   similar than the observed triplet; with **Eq. (2)** (a only), 0.01%
//!   ([`metric`]).
//!
//! # Model and simplifications
//!
//! [`clone_audit`] audits an explicit 50^3 finite-clone-product variant
//! using Table 1 marginal widths. The paper gives 125,000 distinct combinations
//! but does not state a 50-clone pool. This variant gives 1.0888%; the retained
//! baseline gives 1.08904% versus 0.9096%. Both remain mismatches.
//!
//! [`covariance`] draws correlated Cartesian clones from the public DES Y4
//! covariance of 2016 QV89. This later catalogue lacks UH15 and QU89; their
//! covariances are not invented. Replacing QV89 alone gives 1.08908%, not a
//! solution of the gap. An explicitly separate selection variant applies the
//! cited dlFM perigee/declination cuts and gives 0.70244%; it is not chosen as
//! a replacement to improve agreement. See `data/README.md` for provenance.
//!
//! The average metric is a sum of one-element pair expectations. Keeping
//! those marginals fixed while changing within-object cross-element pairing
//! leaves the full Cartesian-product average exactly unchanged. Missing
//! cross-element correlations alone therefore do not explain the mismatch;
//! nonlinear marginal shapes, the original fits and control-population
//! selection remain unresolved. The cause is not quantitatively isolated.
//!
//! Not reproduced: the MPC Set 1 / Set 2 fractions (3.2%, 0.077%; Set 1 a-only
//! 0.08%) need the 9 June 2018 MPC orbit file; the Haumea-family range
//! (0.0024–1.28) needs that family's elements; the clone survival fractions
//! (36/45/89% forward), σ-growth slope m ≈ 0.4, ~100 Myr cohesion time and
//! resonance occupancy (21/8/14%) need 4.5 Gyr Mercury6 integrations of
//! clones drawn from the unpublished covariances.

pub mod elements;
pub mod metric;

pub mod clone_audit;
pub mod covariance;
