//! Reproduction of C. de la Fuente Marcos, R. de la Fuente Marcos & S. J.
//! Aarseth (2017), "Binary stripping as a plausible origin of correlated pairs
//! of extreme trans-Neptunian objects", Ap&SS (arXiv:1709.06813).
//!
//! # The paper
//!
//! The ETNOs (474640) 2004 VN112 and 2013 RF98 have nearly parallel orbital
//! poles and perihelion directions and similar visible spectra. The paper
//! argues the pair is too well aligned to be chance (Sects. 2.2, 2.4) and runs
//! 500 000 direct N-body flybys of a wide binary ETNO past a 2–20 M⊕
//! trans-Plutonian planet (Sect. 4, Hermite code of Aarseth 2003) to show that
//! the dissociated couples come out with almost identical i, Ω and ω.
//!
//! # What is reproduced
//!
//! The pair geometry, the chance-alignment probabilities, and the Hill radii.
//! The Sect. 4–5 N-body ensembles are not (see "Not reproduced").
//!
//! | Quantity | Published (where) | Module |
//! |---|---|---|
//! | Δa, Δe, Δi, ΔΩ, Δω, Δτ_q | 32.6 AU, 0.0465, 3.99°, 1.61°, 15.26°, 56 d (Sect. 2.1, from Table 1) | [`pair`] |
//! | pole separation | 4.059° ± 0.003° (Sect. 2.1) | [`pair`] |
//! | perihelion-direction separation | 14.1° ± 0.7° (Sect. 2.1) | [`pair`] |
//! | perihelion-velocity separation | 14.1° (Sect. 2.1) | [`pair`] |
//! | aphelia Q | 586 AU, 662 AU (Table 1) | [`pair`] |
//! | p-value, 2 of 378 pairs | 0.00529 (Sect. 2.4) | [`chance`] |
//! | isotropic orientations, 28 orbits, X = 5°, Y = 15° | 0.061 pairs, probability 0.00016 (Sect. 2.2, Bogart & Noerdlinger eq. 1b) | [`chance`] |
//! | Monte Carlo P(α_q < 15°) | 0.030 (Sect. 2.2) | [`chance`] |
//! | Monte Carlo P(α_p < 5°) | 0.023 (Sect. 2.2) | [`chance`] |
//! | Monte Carlo joint P | < 0.0019; the (wrong) independent product < 0.0007 (Sect. 2.2) | [`chance`] |
//! | perturber Hill radius, 2–20 M⊕ | 3.49–7.52 AU (Sect. 4) | [`hill`] |
//! | binary-primary Hill radius | ~10⁶ km, ~0.007 AU (Sect. 4) | [`hill`] |
//!
//! # Results
//!
//! - Table 1 geometry: all differences reproduce to the quoted digits; the pole
//!   separation is 4.056° (published 4.059° ± 0.003°, 1σ low, consistent with
//!   rounding of Table 1); perihelion directions 14.19° and perihelion
//!   velocities 14.06° (published 14.1°).
//! - Pair-count p-value 2/378 = 0.00529, exact.
//! - Isotropic estimate: per-pair probability 1.59 × 10⁻⁴ (published 0.00016);
//!   expected pairs 378 × that = 0.0599 against 0.061 (ratio 0.98). We
//!   derive the isotropic probability (see [`chance`]) rather than copy eq. 1b,
//!   which we do not have; counting N²/2 = 392 pairs instead of 378 gives
//!   0.062, so the 2% gap is within how eq. 1b counts pairs.
//! - Monte Carlo (Sect. 2.2 recipe, mean anomaly uniform): P(α_q < 15°) =
//!   0.0297, matching 0.030. P(α_p < 5°) = 0.030 against 0.023 (ratio 1.31)
//!   and the joint probability 0.0025 against "< 0.0019" (ratio ≥ 1.30). The
//!   pole fraction depends only on the i and Ω distributions after selection;
//!   with i uniform on (0, 55)° as stated it stays near 0.030 whether the
//!   selection is applied at a random epoch or at perihelion, so the gap
//!   comes from a detail of the authors' generator we cannot see. The paper's
//!   qualitative point does reproduce: the joint probability is ~2.8× the
//!   independent product (0.0009), i.e. pole and perihelion alignments are
//!   correlated. The paper says "about 20%" of draws survive the q and δ
//!   cuts; ours keeps 45% of the orbits that are within 90 AU (the paper's
//!   denominator is not stated).
//! - Hill radii: perturber 3.49–7.52 AU at its perihelion q = a(1 − e) for
//!   2–20 M⊕; primary 0.0072 AU (1.08 × 10⁶ km) at 474640's perihelion. The
//!   paper does not state the distance; perihelion is the one that matches.
//!
//! # Not reproduced
//!
//! The Sect. 4 disruption statistics (22.3% of 500 000 flybys produce an
//! unbound couple, 87.9% of those with positive energy, ~75% disrupted for
//! encounters inside 0.1 AU) and the Sect. 5 backward integrations (perturber
//! mass > 9 M⊕, a ≈ 350 AU) need the authors' refined encounter geometry and
//! JPL covariance matrices, plus ~10⁶ eight-body Hermite runs with a resolved
//! binary. p9-core has no direct (non-symplectic, close-encounter-resolving)
//! N-body integrator for a hierarchical binary.

pub mod chance;
pub mod hill;
pub mod pair;

/// Published values, in the order of the table above.
pub mod published {
    pub const DELTA_A_AU: f64 = 32.6;
    pub const DELTA_E: f64 = 0.0465;
    pub const DELTA_I_DEG: f64 = 3.99;
    pub const DELTA_NODE_DEG: f64 = 1.61;
    pub const DELTA_PERI_DEG: f64 = 15.26;
    pub const DELTA_TAU_Q_DAYS: f64 = 56.0;
    pub const POLE_SEP_DEG: f64 = 4.059;
    pub const POLE_SEP_SIGMA_DEG: f64 = 0.003;
    pub const PERIHELION_SEP_DEG: f64 = 14.1;
    pub const PERIHELION_SEP_SIGMA_DEG: f64 = 0.7;
    pub const VELOCITY_SEP_DEG: f64 = 14.1;
    pub const APHELION_VN112_AU: f64 = 586.0;
    pub const APHELION_RF98_AU: f64 = 662.0;
    /// Known ETNOs as of 2017 August 29 (Sect. 1) and qualifying pairs (Sect. 2.4).
    pub const N_ETNOS: u64 = 28;
    pub const N_QUALIFYING_PAIRS: u64 = 2;
    pub const PAIR_COUNT: u64 = 378;
    pub const PAIR_P_VALUE: f64 = 0.00529;
    pub const ISOTROPIC_EXPECTED_PAIRS: f64 = 0.061;
    pub const ISOTROPIC_PROBABILITY: f64 = 0.00016;
    pub const MC_PERIHELION_FRACTION: f64 = 0.030;
    pub const MC_POLE_FRACTION: f64 = 0.023;
    /// Upper bound: "less than 0.0019".
    pub const MC_JOINT_UPPER: f64 = 0.0019;
    /// Upper bound on the (wrong) independent product: "less than 0.0007".
    pub const MC_PRODUCT_UPPER: f64 = 0.0007;
    pub const PERTURBER_HILL_AU: (f64, f64) = (3.49, 7.52);
    pub const PRIMARY_HILL_AU: f64 = 0.007;
}
