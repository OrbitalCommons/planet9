//! Headline numbers of de la Fuente Marcos, de la Fuente Marcos & Aarseth
//! (2017), arXiv:1709.06813. One test per number; tolerances are stated next
//! to each assertion.

use p9_2017_binary_stripping::chance::{
    isotropic_pair_probability, pair_count, pair_count_p_value, pair_fractions,
    synthetic_population, Epoch, PairFractions, PERIHELION_CUT_DEG, POLE_CUT_DEG,
};
use p9_2017_binary_stripping::hill::{
    perturber_hill_radius_au, primary_hill_radius_au, PERTURBER_MASS_RANGE_EARTH,
};
use p9_2017_binary_stripping::pair::{pair_geometry, PairGeometry, RF98, VN112};
use p9_2017_binary_stripping::published as p;
use rand::rngs::StdRng;
use rand::SeedableRng;

fn geometry() -> PairGeometry {
    pair_geometry(&VN112, &RF98)
}

// ---- Sect. 2.1: relative elements from Table 1 --------------------------
// Differences of tabulated numbers; the tolerance is half a unit in the last
// digit the paper quotes.

#[test]
fn delta_elements_match_sect_2_1() {
    let g = geometry();
    assert!((g.delta_a - p::DELTA_A_AU).abs() <= 0.05, "{}", g.delta_a);
    assert!((g.delta_e - p::DELTA_E).abs() <= 0.00005, "{}", g.delta_e);
    assert!(
        (g.delta_i_deg - p::DELTA_I_DEG).abs() <= 0.005,
        "{}",
        g.delta_i_deg
    );
    assert!((g.delta_node_deg - p::DELTA_NODE_DEG).abs() <= 0.005);
    assert!((g.delta_peri_deg - p::DELTA_PERI_DEG).abs() <= 0.005);
    assert_eq!(g.delta_tau_q_days, p::DELTA_TAU_Q_DAYS);
}

#[test]
fn pole_separation_4_059_deg() {
    // Published 4.059 ± 0.003 deg; ours 4.056 from the rounded Table 1
    // elements. Tolerance: the paper's 1-sigma, plus 0.001 deg for rounding.
    let g = geometry();
    assert!(
        (g.pole_sep_deg - p::POLE_SEP_DEG).abs() <= p::POLE_SEP_SIGMA_DEG + 0.001,
        "{}",
        g.pole_sep_deg
    );
}

#[test]
fn perihelion_separation_14_1_deg() {
    // Published 14.1 ± 0.7 deg; tolerance 0.1 deg (half the last quoted
    // digit, well inside the paper's 1-sigma).
    let g = geometry();
    assert!(
        (g.perihelion_sep_deg - p::PERIHELION_SEP_DEG).abs() <= 0.1,
        "{}",
        g.perihelion_sep_deg
    );
    assert!((g.perihelion_sep_deg - p::PERIHELION_SEP_DEG).abs() < p::PERIHELION_SEP_SIGMA_DEG);
}

#[test]
fn perihelion_velocity_separation_14_1_deg() {
    // Half a unit in the last quoted digit.
    let g = geometry();
    assert!(
        (g.velocity_sep_deg - p::VELOCITY_SEP_DEG).abs() <= 0.05,
        "{}",
        g.velocity_sep_deg
    );
}

#[test]
fn aphelia_586_and_662_au() {
    // Table 1 quotes Q = 586 +- 2 and 662 +- 20 AU; a(1+e) from the rounded a
    // and e gives 585.5 and 662.1. Tolerance: 1 AU.
    assert!(
        (VN112.aphelion() - p::APHELION_VN112_AU).abs() <= 1.0,
        "{}",
        VN112.aphelion()
    );
    assert!(
        (RF98.aphelion() - p::APHELION_RF98_AU).abs() <= 1.0,
        "{}",
        RF98.aphelion()
    );
}

// ---- Sect. 2.4: pair-count p-value --------------------------------------

#[test]
fn pair_count_p_value_0_00529() {
    assert_eq!(pair_count(p::N_ETNOS), p::PAIR_COUNT);
    let pv = pair_count_p_value(p::N_QUALIFYING_PAIRS, p::N_ETNOS);
    // 2/378 = 0.0052910; published to 3 significant figures.
    assert!((pv - p::PAIR_P_VALUE).abs() <= 0.000005, "{pv}");
}

// ---- Sect. 2.2: isotropic orientations ----------------------------------

#[test]
fn isotropic_probability_0_00016() {
    // Ours 1.586e-4; published 0.00016 (2 significant figures, +-0.000005).
    let iso = isotropic_pair_probability(POLE_CUT_DEG, PERIHELION_CUT_DEG);
    assert!((iso - p::ISOTROPIC_PROBABILITY).abs() <= 0.000005, "{iso}");
}

#[test]
fn isotropic_expected_pairs_0_061() {
    // Ours 378 * 1.586e-4 = 0.0599, published 0.061: ratio 0.98, outside the
    // quoted rounding. We derive the isotropic probability instead of using
    // Bogart & Noerdlinger eq. 1b (not available); counting N^2/2 pairs gives
    // 0.062, so a 3% tolerance covers how the pairs are counted.
    let n = isotropic_pair_probability(POLE_CUT_DEG, PERIHELION_CUT_DEG)
        * pair_count(p::N_ETNOS) as f64;
    let ratio = n / p::ISOTROPIC_EXPECTED_PAIRS;
    assert!((ratio - 0.982).abs() < 0.005, "ours {n}, ratio {ratio}");
    assert!((ratio - 1.0).abs() < 0.03, "ratio {ratio}");
}

// ---- Sect. 2.2: synthetic-population Monte Carlo -------------------------

fn monte_carlo(n_survivors: usize, n_pairs: u64) -> PairFractions {
    let mut rng = StdRng::seed_from_u64(1709_06813);
    let pop = synthetic_population(n_survivors, Epoch::Random, &mut rng);
    pair_fractions(&pop.survivors, n_pairs, &mut rng)
}

/// Reduced scale: 20 000 survivors, 10^6 pairs (about 2 s in release).
/// Binomial noise on 0.03 with 10^6 pairs is 0.00017; on 0.0025 it is 0.00005.
fn reduced() -> PairFractions {
    monte_carlo(20_000, 1_000_000)
}

#[test]
fn mc_perihelion_fraction_0_030() {
    // Published 0.030; ours 0.0297. Tolerance 0.002: rounding (0.0005) plus
    // a few sigma of Monte Carlo noise from the finite survivor pool.
    let f = reduced();
    assert!(
        (f.perihelion - p::MC_PERIHELION_FRACTION).abs() <= 0.002,
        "{}",
        f.perihelion
    );
}

#[test]
fn mc_pole_fraction_0_023_not_reproduced() {
    // Published 0.023; ours 0.030, ratio 1.31. Not reproduced (see lib.rs:
    // the gap is in the authors' i/Omega generation, not in the selection
    // epoch). Assert what the model gives, +-0.002.
    let f = reduced();
    assert!((f.pole - 0.030).abs() <= 0.002, "{}", f.pole);
    let ratio = f.pole / p::MC_POLE_FRACTION;
    assert!(ratio > 1.2 && ratio < 1.45, "ratio {ratio}");
}

#[test]
fn mc_joint_probability_below_0_0019_not_reproduced() {
    // Published "less than 0.0019"; ours 0.0025 (ratio 1.30 to the bound),
    // following the pole-fraction excess. Assert ours, +-0.0003.
    let f = reduced();
    assert!((f.joint - 0.0025).abs() <= 0.0003, "{}", f.joint);
    assert!(f.joint > p::MC_JOINT_UPPER);
}

#[test]
fn mc_joint_exceeds_independent_product() {
    // The paper's point in Sect. 2.2: pole and perihelion alignments are
    // correlated, so the joint probability is well above the product of the
    // marginals (published: joint < 0.0019 vs product < 0.0007, ratio ~2.7).
    // Ours: 0.0025 vs 0.0009. Require a ratio above 2.
    let f = reduced();
    let product = f.perihelion * f.pole;
    assert!(
        f.joint > 2.0 * product,
        "joint {} product {product}",
        f.joint
    );
}

#[test]
#[ignore = "paper-scale Monte Carlo, about 20 s in release"]
fn mc_full_scale() {
    // 200 000 survivors, 10^7 pairs; same tolerances as the reduced tests.
    let f = monte_carlo(200_000, 10_000_000);
    assert!(
        (f.perihelion - p::MC_PERIHELION_FRACTION).abs() <= 0.002,
        "{}",
        f.perihelion
    );
    assert!((f.pole - 0.030).abs() <= 0.002, "{}", f.pole);
    assert!((f.joint - 0.0025).abs() <= 0.0003, "{}", f.joint);
    assert!(f.joint > 2.0 * f.perihelion * f.pole);
}

// ---- Sect. 4: Hill radii ------------------------------------------------

#[test]
fn perturber_hill_radius_3_49_to_7_52_au() {
    // Half a unit in the last quoted digit.
    let (lo, hi) = PERTURBER_MASS_RANGE_EARTH;
    let (r_lo, r_hi) = (perturber_hill_radius_au(lo), perturber_hill_radius_au(hi));
    assert!((r_lo - p::PERTURBER_HILL_AU.0).abs() <= 0.005, "{r_lo}");
    assert!((r_hi - p::PERTURBER_HILL_AU.1).abs() <= 0.005, "{r_hi}");
}

#[test]
fn primary_hill_radius_0_007_au() {
    // "of order 10^6 km or about 0.007 AU": ours 0.0072 AU. Tolerance:
    // half a unit in the quoted digit (0.0005 AU).
    let rh = primary_hill_radius_au();
    assert!((rh - p::PRIMARY_HILL_AU).abs() <= 0.0005, "{rh}");
}
