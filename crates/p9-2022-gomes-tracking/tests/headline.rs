//! Headline reproduction of Gomes et al. (2023), arXiv:2212.09594.

use p9_2022_gomes_tracking::envelope::{
    detection_distance_au, sigma_at_distance, sigma_needed_at_400, Setup,
};
use p9_2022_gomes_tracking::fisher::{
    juno_cassini, mars_ranging, Nuisance, RangeSet, SkySummary, TidalFisher,
};
use p9_2022_gomes_tracking::published::*;
use p9_core::constants::{EARTH_MASS_SOLAR, GM_MARS, GM_SUN};

fn assert_ratio(label: &str, ours: f64, published: f64, tol: f64) {
    let ratio = ours / published;
    eprintln!("{label}: ours {ours:.4e}, published {published:.3e}, ratio {ratio:.3}");
    assert!((ratio - 1.0).abs() < tol, "{label}: ratio {ratio}");
}

fn summary(sets: &[RangeSet], nuisance: Nuisance) -> SkySummary {
    SkySummary::of(&TidalFisher::from_ranging(sets, 1.0, nuisance).sky_map(3000))
}

/// Section 2, eqs (2)-(10). The paper prints these as "approximately" to
/// one or two figures (3e-11 is 3.3e-11 to two), so 12%.
#[test]
fn back_of_the_envelope_displacements() {
    let x = Setup::nominal();
    let t = T_YEARS;
    let tol = 0.12;
    assert_ratio("eq. 2 epsilon", x.epsilon(), EPSILON, tol);
    assert_ratio(
        "eq. 3 shift (m)",
        x.constant_acceleration_shift_m(t),
        CONSTANT_SHIFT_M,
        tol,
    );
    assert_ratio(
        "eq. 4 shift (uas)",
        x.constant_acceleration_shift_uas(t),
        CONSTANT_SHIFT_UAS,
        tol,
    );
    assert_ratio(
        "eq. 5 radial shift (m)",
        x.radial_shift_m(),
        RADIAL_SHIFT_M,
        tol,
    );
    assert_ratio(
        "eq. 6 period lag (uas)",
        x.period_lag_uas(t),
        PERIOD_LAG_UAS,
        tol,
    );
    assert_ratio(
        "eq. 7 nodal precession (uas)",
        x.precession_uas(t),
        NODAL_PRECESSION_UAS,
        tol,
    );
    assert_ratio(
        "eq. 7 apsidal precession (uas)",
        2.0 * x.precession_uas(t),
        APSIDAL_PRECESSION_UAS,
        tol,
    );
    assert_ratio(
        "eq. 8 apsidal range (m)",
        x.apsidal_range_m(t),
        APSIDAL_RANGE_M,
        tol,
    );
    assert_ratio("eq. 9 quadrupole (m)", x.quadrupole_m(), QUADRUPOLE_M, tol);
    assert_ratio(
        "eq. 10 quadrupole (uas)",
        x.quadrupole_uas(),
        QUADRUPOLE_UAS,
        tol,
    );
}

/// Section 2.1 and Section 8: the M_X / d_X^3 conversions. The threshold is
/// exact; the reach distances are printed to two figures (5%).
#[test]
fn tidal_scaling_of_the_detection_thresholds() {
    assert_ratio(
        "sigma for 5 M_earth at 800 AU",
        sigma_needed_at_400(5.0, 800.0, 5.0),
        SIGMA_CONCLUSIVE,
        1e-12,
    );
    assert_ratio(
        "Earth-mass reach (AU)",
        detection_distance_au(1.0, 5.0, SIGMA_90_PERCENT),
        EARTH_MASS_REACH_AU,
        0.05,
    );
    let mars_mass_earth = GM_MARS / (GM_SUN * EARTH_MASS_SOLAR);
    assert_ratio(
        "Mars-mass reach (AU)",
        detection_distance_au(mars_mass_earth, 5.0, SIGMA_90_PERCENT),
        MARS_MASS_REACH_AU,
        0.05,
    );
    assert_ratio(
        "Fienga et al. (2020) equivalent sigma",
        sigma_needed_at_400(5.0, 600.0, 3.0),
        FIENGA_2020_SIGMA,
        0.05,
    );
    assert_ratio(
        "large-KBO mass floor",
        sigma_at_distance(KBO_MASS_UNCERTAINTY_EARTH, 400.0 * 400.0 / KBO_DISTANCE_AU),
        KBO_MASS_FLOOR_EARTH,
        1e-9,
    );
}

/// Table 4 against its own thresholds: 5 M_earth at 400 AU is a 5-sigma
/// detection where sigma_M < 1, and at 800 AU where sigma_M < 0.125. Every
/// row's sky fractions must then be 100% when its maximum is below the
/// threshold, 0% when its minimum is above it, strictly between otherwise,
/// and on the right side of 50% given its median.
#[test]
fn table_4_is_consistent_with_its_thresholds() {
    for (name, [min, median, max], fractions) in TABLE_4 {
        for (threshold, f) in [(1.0, fractions[0]), (SIGMA_CONCLUSIVE, fractions[1])] {
            if max < threshold {
                assert_eq!(f, 100.0, "{name} at {threshold}");
            } else if min > threshold {
                assert_eq!(f, 0.0, "{name} at {threshold}");
            } else {
                assert!(f > 0.0 && f < 100.0, "{name} at {threshold}: {f}");
                assert_eq!(f > 50.0, median < threshold, "{name} at {threshold}");
            }
        }
    }
}

/// Table 4, "Old + Juno/Cassini": sigma_M = 0.16 / 0.35 / 2.87 M_earth
/// (min / median / max) and sky fractions 87.3% and 0.0%.
///
/// DOES NOT REPRODUCE, except for the maximum. The reduced forecast (two-body
/// orbits of Earth, Jupiter and Saturn; ranging only; nuisance parameters:
/// 18 state components, the Sun's mass, two Kuiper-belt rings) gives
/// 0.026 / 0.048 / 3.5 and 98% / 85%: ratios 0.16, 0.14 and 1.22. It is
/// missing the planetary masses, the 343 asteroids, J2, the outer planets
/// and the stochastic Kuiper-belt covariance, all of which can only raise
/// sigma_M. The asserted values are the model's, not the paper's.
#[test]
fn reduced_juno_cassini_forecast_is_too_optimistic() {
    let (_, [min_pub, median_pub, max_pub], _) = TABLE_4[ROW_OLD_JUNO_CASSINI];
    let s = summary(&juno_cassini(), Nuisance::WITH_RINGS);
    eprintln!("{s:?}");
    eprintln!(
        "ratios to Table 4: min {:.2}, median {:.2}, max {:.2}",
        s.min / min_pub,
        s.median / median_pub,
        s.max / max_pub
    );
    assert!((s.min / min_pub - 0.16).abs() < 0.02);
    assert!((s.median / median_pub - 0.14).abs() < 0.02);
    assert!((s.max / max_pub - 1.22).abs() < 0.1);
    assert!((s.f400 - 0.984).abs() < 0.01);
    assert!((s.f800 - 0.853).abs() < 0.02);
}

/// Section 5.4 remarks that in every case but the Kuiper-belt floor "the
/// pole is the weak spot". The reduced forecast has its worst direction
/// within 5 degrees of an ecliptic pole once the ring masses are free, and
/// freeing them is what raises the polar sigma_M from 0.8 to 3.5 M_earth: a
/// polar Planet X and an ecliptic ring raise the same quadrupole.
#[test]
fn ecliptic_pole_is_the_weak_spot_because_of_the_rings() {
    let jc = juno_cassini();
    let states_only = summary(&jc, Nuisance::STATES_ONLY);
    let with_rings = summary(&jc, Nuisance::WITH_RINGS);
    eprintln!("states only: {states_only:?}");
    eprintln!("with rings:  {with_rings:?}");
    assert!(with_rings.max_latitude_deg.abs() > 85.0);
    assert!(with_rings.max > 4.0 * states_only.max);
    // Away from the pole the rings cost a factor of about two.
    assert!((with_rings.median / states_only.median - 2.16).abs() < 0.2);
}

/// Table 4, "Nominal": 0.12 / 0.22 / 1.07 M_earth, 99.2% and 4.8%.
///
/// DOES NOT REPRODUCE. Adding the Mars ranging of Table 3 to the reduced
/// forecast gives 0.010 / 0.015 / 2.7 (ratios 0.09, 0.07, 2.5) and 99.5% /
/// 95%. Millimetre-level Mars ranging with no asteroid masses to
/// marginalise over is far more informative here than in the paper, where
/// "Old + Mars" alone reaches only 1.16 / 1.54 / 4.23; the paper's finding
/// that Juno/Cassini outweigh Mars is not reproduced either (our Mars-only
/// median, 0.031, is below our Juno/Cassini-only 0.048).
#[test]
fn reduced_nominal_forecast_is_too_optimistic() {
    let (_, [min_pub, median_pub, max_pub], _) = TABLE_4[ROW_NOMINAL];
    let mut all = juno_cassini();
    all.extend(mars_ranging());
    let s = summary(&all, Nuisance::WITH_RINGS);
    eprintln!("{s:?}");
    eprintln!(
        "ratios to Table 4: min {:.3}, median {:.3}, max {:.2}",
        s.min / min_pub,
        s.median / median_pub,
        s.max / max_pub
    );
    assert!((s.min / min_pub - 0.086).abs() < 0.01);
    assert!((s.median / median_pub - 0.067).abs() < 0.01);
    assert!((s.max / max_pub - 2.5).abs() < 0.2);

    let mars_only = summary(&mars_ranging(), Nuisance::WITH_RINGS);
    let jc_only = summary(&juno_cassini(), Nuisance::WITH_RINGS);
    assert!(mars_only.median < jc_only.median);
}
