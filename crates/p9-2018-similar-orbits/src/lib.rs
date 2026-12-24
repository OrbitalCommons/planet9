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
//! The metric is Eq. (1) as printed: a sum over ordered pairs j ≠ k of the
//! squared differences in a, e and i, each scaled by the pair mean, without
//! a square root. The triplet's "current average distance" averages the
//! metric over clone combinations; the paper draws clones from the fit
//! covariance matrices, which are not published, so the clones here are
//! independent Gaussians with the Table 1 1σ widths. The dlFM control
//! population is sampled uniformly in a, e and i, with q = a(1 − e) kept in
//! (30, 90) AU by rejection.
//!
//! Not reproduced: the MPC Set 1 / Set 2 fractions (3.2%, 0.077%; Set 1 a-only
//! 0.08%) need the 9 June 2018 MPC orbit file; the Haumea-family range
//! (0.0024–1.28) needs that family's elements; the clone survival fractions
//! (36/45/89% forward), σ-growth slope m ≈ 0.4, ~100 Myr cohesion time and
//! resonance occupancy (21/8/14%) need 4.5 Gyr Mercury6 integrations of
//! clones drawn from the unpublished covariances.

pub mod elements;
pub mod metric;
