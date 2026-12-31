//! Headline numbers of de la Fuente Marcos, de la Fuente Marcos & Aarseth
//! (2017), arXiv:1709.06813. One test per number; tolerances are stated next
//! to each assertion.

use p9_2017_binary_stripping::chance::{
    isotropic_pair_probability, mean_and_scatter, monte_carlo, pair_count, pair_count_p_value,
    Epoch, PairFractions, PERIHELION_CUT_DEG, POLE_CUT_DEG, SEED,
};
use p9_2017_binary_stripping::hill::{
    perturber_hill_radius_au, primary_hill_radius_au, PERTURBER_MASS_RANGE_EARTH,
};
use p9_2017_binary_stripping::pair::{
    pair_geometry, PairGeometry, RF98_BARYCENTRIC, RF98_HELIOCENTRIC, VN112_BARYCENTRIC,
    VN112_HELIOCENTRIC,
};
use p9_2017_binary_stripping::published as p;

fn heliocentric() -> PairGeometry {
    pair_geometry(&VN112_HELIOCENTRIC, &RF98_HELIOCENTRIC)
}

fn barycentric() -> PairGeometry {
    pair_geometry(&VN112_BARYCENTRIC, &RF98_BARYCENTRIC)
}

// ---- Sect. 2.1: relative elements from Table 1 --------------------------
// Differences of tabulated numbers; the tolerance is half a unit in the last
// digit the paper quotes.

#[test]
fn delta_elements_match_sect_2_1() {
    // "the relative differences in (heliocentric) a, e, i, Omega, omega and
    // time of perihelion passage".
    let g = heliocentric();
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
    // The barycentric columns give 67 days, so the 56 days is heliocentric
    // as stated.
    assert_eq!(barycentric().delta_tau_q_days, 67.0);
}

#[test]
fn pole_separation_4_059_deg() {
    // Published 4.059 +- 0.003 deg. The barycentric columns of Table 1 give
    // 4.0589: tolerance half a unit in the last printed digit.
    let bary = barycentric().pole_sep_deg;
    assert!((bary - p::POLE_SEP_DEG).abs() < 0.0005, "{bary}");
    // The heliocentric columns give 4.0557, which rounds to 4.056 (the value
    // de Leon et al. 2017 print for the same elements), not to 4.059.
    let helio = heliocentric().pole_sep_deg;
    assert!((helio - 4.0557).abs() < 0.0001, "{helio}");
    assert!((helio - p::POLE_SEP_DEG).abs() > p::POLE_SEP_SIGMA_DEG);
}

#[test]
fn perihelion_separation_14_1_deg() {
    // Published "14.1 (14.1 +- 0.7)" deg. Neither column's nominal value
    // rounds to it: heliocentric 14.19, barycentric 14.21. Both are within
    // 0.12 deg, a sixth of the paper's 1-sigma. Recorded as a 0.1 deg miss
    // in the last printed digit.
    for (g, ours) in [(heliocentric(), 14.187), (barycentric(), 14.210)] {
        assert!(
            (g.perihelion_sep_deg - ours).abs() < 0.001,
            "{}",
            g.perihelion_sep_deg
        );
        let miss = g.perihelion_sep_deg - p::PERIHELION_SEP_DEG;
        assert!(miss > 0.05 && miss < 0.12, "{miss}");
        assert!(miss < p::PERIHELION_SEP_SIGMA_DEG);
    }
}

#[test]
fn perihelion_velocity_separation_14_1_deg() {
    // Half a unit in the last quoted digit; met by both columns (14.06
    // heliocentric, 14.08 barycentric).
    for g in [heliocentric(), barycentric()] {
        assert!(
            (g.velocity_sep_deg - p::VELOCITY_SEP_DEG).abs() <= 0.05,
            "{}",
            g.velocity_sep_deg
        );
    }
}

#[test]
fn aphelia_of_both_columns() {
    // Table 1 quotes heliocentric Q = 586 +- 2 and 662 +- 20 AU and
    // barycentric 607 and 692 AU; a(1+e) from the rounded a and e gives
    // 585.5, 662.1, 607.3 and 692.0. Tolerance: 1 AU.
    for (orbit, published) in [
        (VN112_HELIOCENTRIC, p::APHELION_VN112_AU),
        (RF98_HELIOCENTRIC, p::APHELION_RF98_AU),
        (VN112_BARYCENTRIC, p::APHELION_BARYCENTRIC_AU.0),
        (RF98_BARYCENTRIC, p::APHELION_BARYCENTRIC_AU.1),
    ] {
        assert!(
            (orbit.aphelion() - published).abs() <= 1.0,
            "{} {}",
            orbit.name,
            orbit.aphelion()
        );
    }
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
//
// The selection is the specified one (`Epoch::Perigee`: 90 AU and declination
// cuts at the closest approach of the test orbit and Earth's orbit, as in
// arXiv:1406.0715 Sect. 2). None of the three published fractions is
// reproduced; the tests pin what the specification gives and the size of
// each miss. Eight paper-scale realizations (`mc_full_scale`) give
//   P(alpha_q < 15 deg) 0.04174 +- 0.00009   published 0.030
//   P(alpha_p < 5 deg)  0.03059 +- 0.00008   published 0.023
//   joint               0.002787 +- 0.000016 published < 0.0019
// where +- is the scatter of one realization.

/// Reduced scale: 20 000 survivors, 10^6 pairs (about 1 s in release). The
/// scatter of one such realization is about 0.0003 on the two marginal
/// fractions and 0.00006 on the joint one; the tolerances below are 4 to 5
/// times that.
fn reduced(epoch: Epoch) -> PairFractions {
    monte_carlo(20_000, 1_000_000, epoch, SEED).1
}

#[test]
fn mc_perihelion_fraction_0_030_not_reproduced() {
    // Published 0.030; ours 0.042, ratio 1.39. Assert ours, +-0.0015.
    let f = reduced(Epoch::Perigee);
    assert!((f.perihelion - 0.0417).abs() <= 0.0015, "{}", f.perihelion);
    let ratio = f.perihelion / p::MC_PERIHELION_FRACTION;
    assert!(ratio > 1.3 && ratio < 1.5, "ratio {ratio}");
}

#[test]
fn mc_pole_fraction_0_023_not_reproduced() {
    // Published 0.023; ours 0.031, ratio 1.33. Assert ours, +-0.0015.
    let f = reduced(Epoch::Perigee);
    assert!((f.pole - 0.0306).abs() <= 0.0015, "{}", f.pole);
    let ratio = f.pole / p::MC_POLE_FRACTION;
    assert!(ratio > 1.25 && ratio < 1.42, "ratio {ratio}");
}

#[test]
fn mc_joint_probability_below_0_0019_not_reproduced() {
    // Published "less than 0.0019"; ours 0.0028 (ratio 1.47 to the bound).
    // Assert ours, +-0.0003.
    let f = reduced(Epoch::Perigee);
    assert!((f.joint - 0.0028).abs() <= 0.0003, "{}", f.joint);
    assert!(f.joint > p::MC_JOINT_UPPER);
}

#[test]
fn mc_joint_exceeds_independent_product() {
    // The paper's point in Sect. 2.2: pole and perihelion alignments are
    // correlated, so the joint probability is well above the product of the
    // marginals (published: joint < 0.0019 vs product < 0.0007, ratio ~2.7).
    // Ours: 0.0028 vs 0.0013, ratio 2.2. Require a ratio above 1.8.
    let f = reduced(Epoch::Perigee);
    let product = f.perihelion * f.pole;
    assert!(
        f.joint > 1.8 * product,
        "joint {} product {product}",
        f.joint
    );
}

#[test]
fn mc_random_epoch_variant() {
    // Not the specified selection: cuts applied to the heliocentric position
    // at a uniformly drawn mean anomaly, which this crate adopted before the
    // perigee description in arXiv:1406.0715 was read. It gives
    // P(alpha_q) = 0.0297 (the published 0.030), P(alpha_p) = 0.030 and
    // joint 0.0025. Kept to record that the earlier agreement of the
    // perihelion fraction came from a selection the paper does not describe.
    let f = reduced(Epoch::Random);
    assert!(
        (f.perihelion - p::MC_PERIHELION_FRACTION).abs() <= 0.002,
        "{}",
        f.perihelion
    );
    assert!((f.pole - 0.030).abs() <= 0.002, "{}", f.pole);
    assert!((f.joint - 0.0025).abs() <= 0.0003, "{}", f.joint);
    assert!(f.joint > p::MC_JOINT_UPPER);
}

/// Mean and scatter over `n` realizations at paper scale: (perihelion, pole,
/// joint), each (mean, sd of one realization).
fn full_scale(epoch: Epoch, n: u64) -> [(f64, f64); 3] {
    let runs: Vec<PairFractions> = (0..n)
        .map(|k| monte_carlo(200_000, 10_000_000, epoch, SEED + k).1)
        .collect();
    let column = |pick: fn(&PairFractions) -> f64| {
        mean_and_scatter(&runs.iter().map(pick).collect::<Vec<_>>())
    };
    [
        column(|f| f.perihelion),
        column(|f| f.pole),
        column(|f| f.joint),
    ]
}

#[test]
#[ignore = "paper-scale Monte Carlo, 8 realizations of each selection, about 4 min in release"]
fn mc_full_scale() {
    // 200 000 survivors, 10^7 pairs, 8 seeds. Tolerances on the means are
    // about 5 times the scatter of one realization.
    let [peri, pole, joint] = full_scale(Epoch::Perigee, 8);
    eprintln!("perigee (specified): perihelion {peri:.6?} pole {pole:.6?} joint {joint:.7?}");
    assert!((peri.0 - 0.04174).abs() <= 0.0005, "{peri:?}");
    assert!((pole.0 - 0.03059).abs() <= 0.0005, "{pole:?}");
    assert!((joint.0 - 0.002787).abs() <= 0.00008, "{joint:?}");
    assert!(joint.1 < 0.00004, "{joint:?}");
    // The miss is far outside the Monte Carlo scatter.
    assert!(joint.0 - p::MC_JOINT_UPPER > 20.0 * joint.1);
    assert!(joint.0 > 1.8 * peri.0 * pole.0);

    let [peri, pole, joint] = full_scale(Epoch::Random, 8);
    eprintln!("random epoch (variant): perihelion {peri:.6?} pole {pole:.6?} joint {joint:.7?}");
    assert!((peri.0 - 0.02975).abs() <= 0.0005, "{peri:?}");
    assert!((pole.0 - 0.03038).abs() <= 0.0008, "{pole:?}");
    assert!((joint.0 - 0.002494).abs() <= 0.00008, "{joint:?}");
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
