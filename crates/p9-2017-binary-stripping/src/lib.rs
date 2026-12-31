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
//! | Δa, Δe, Δi, ΔΩ, Δω, Δτ_q (heliocentric) | 32.6 AU, 0.0465, 3.99°, 1.61°, 15.26°, 56 d (Sect. 2.1, from Table 1) | [`pair`] |
//! | pole separation (barycentric) | 4.059° ± 0.003° (Sect. 2.1) | [`pair`] |
//! | perihelion-direction separation | 14.1° ± 0.7° (Sect. 2.1) | [`pair`] |
//! | perihelion-velocity separation | 14.1° (Sect. 2.1) | [`pair`] |
//! | aphelia Q | heliocentric 586 AU, 662 AU; barycentric 607 AU, 692 AU (Table 1) | [`pair`] |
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
//! - Table 1 geometry: the heliocentric differences reproduce to the quoted
//!   digits. Table 1 has a heliocentric and a barycentric column for each
//!   object, and the published pole separation is the barycentric one: the
//!   barycentric columns give 4.0589° (published 4.059° ± 0.003°), the
//!   heliocentric ones 4.0557° (the 4.056° of de León et al. 2017 for the
//!   same elements). Perihelion directions are 14.19° heliocentric and
//!   14.21° barycentric against the published 14.1° ± 0.7°: neither rounds
//!   to it, a 0.1° miss in the last digit that the paper does not explain.
//!   Perihelion velocities 14.06° and 14.08° (published 14.1°). Aphelia of
//!   all four columns agree to 1 AU.
//! - Pair-count p-value 2/378 = 0.00529, exact.
//! - Isotropic estimate: per-pair probability 1.59 × 10⁻⁴ (published 0.00016);
//!   expected pairs 378 × that = 0.0599 against 0.061 (ratio 0.98). We
//!   derive the isotropic probability (see [`chance`]) rather than copy eq. 1b,
//!   which we do not have; counting N²/2 = 392 pairs instead of 378 gives
//!   0.062, so the 2% gap is within how eq. 1b counts pairs.
//! - Monte Carlo (Sect. 2.2). The selection is applied at perigee, the
//!   closest approach of the test orbit and Earth's orbit, with the
//!   geocentric declination there, as the paper specifies through
//!   arXiv:1406.0715 (see [`chance`]). None of the three published fractions
//!   is reproduced. Mean and scatter of eight realizations of 200 000
//!   survivors and 10⁷ pairs:
//!
//!   | | published | at perigee (specified) | random epoch (variant) |
//!   |---|---|---|---|
//!   | P(α_q < 15°) | 0.030 | 0.04174 ± 0.00009 | 0.02975 ± 0.00007 |
//!   | P(α_p < 5°) | 0.023 | 0.03059 ± 0.00008 | 0.03038 ± 0.00017 |
//!   | joint | < 0.0019 | 0.002787 ± 0.000016 | 0.002494 ± 0.000019 |
//!   | independent product | < 0.0007 | 0.001277 | 0.000904 |
//!
//!   The joint probability is 1.47 times the published bound, a miss more
//!   than 50 times the Monte Carlo scatter. The random-epoch variant (cuts
//!   on the heliocentric position at a uniformly drawn mean anomaly) is what
//!   this crate used before the 2014 description was read; its joint
//!   probability was 0.0025 and its perihelion fraction agreed with 0.030,
//!   but the paper does not describe that selection, so the agreement is not
//!   counted. Applying the specification moved the result away from the
//!   published number, not toward it.
//!
//!   Why the specified selection gives 0.042: a declination cut at perigee
//!   confines the perihelion directions to the band |δ| ≲ 24°, 41% of the
//!   sky, and two directions isotropic on the whole sky fall within 15° with
//!   probability 0.017; 0.017 / 0.41 = 0.042. The published 0.030 would need
//!   a band covering 57% of the sky. The pole fraction depends only on the
//!   i and Ω distributions after selection; with i uniform on (0, 55)° as
//!   stated it stays near 0.030 for all three selections. The paper also
//!   says "about 20%" survive the q and δ cuts; ours keeps 32% of all drawn
//!   orbits (51% of those with perigee < 90 AU). So the authors' generator
//!   differs from the printed description in a way neither paper states.
//!
//!   The paper's qualitative point does reproduce: the joint probability is
//!   2.2 times the independent product, i.e. pole and perihelion alignments
//!   are correlated (published bounds: ratio 2.7).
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
    /// Barycentric (see [`crate::pair`]).
    pub const POLE_SEP_DEG: f64 = 4.059;
    pub const POLE_SEP_SIGMA_DEG: f64 = 0.003;
    pub const PERIHELION_SEP_DEG: f64 = 14.1;
    pub const PERIHELION_SEP_SIGMA_DEG: f64 = 0.7;
    pub const VELOCITY_SEP_DEG: f64 = 14.1;
    /// Table 1, heliocentric columns.
    pub const APHELION_VN112_AU: f64 = 586.0;
    pub const APHELION_RF98_AU: f64 = 662.0;
    /// Table 1, barycentric columns: 474640, 2013 RF98.
    pub const APHELION_BARYCENTRIC_AU: (f64, f64) = (607.0, 692.0);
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
