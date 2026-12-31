//! Headline reproduction of Gomes et al. (2023), arXiv:2212.09594.
//!
//! The default suite runs the paper's model (412 parameters, every
//! observation of Table 3) at a two-day integration step. The `#[ignore]`d
//! test repeats it at the half-day step of `ForecastConfig::PAPER`:
//! `cargo test -p p9-2022-gomes-tracking --release -- --ignored --nocapture`.

use nalgebra::{SMatrix, Vector3};
use p9_2022_gomes_tracking::bodies::{SolarSystem, KUIPER_RING_PRIOR_EARTH};
use p9_2022_gomes_tracking::envelope::{
    detection_distance_au, sigma_at_distance, sigma_needed_at_400, Setup,
};
use p9_2022_gomes_tracking::fisher::{
    table_4, Forecast, ForecastConfig, Scenario, SkySummary, TidalFisher, SKY_POINTS,
};
use p9_2022_gomes_tracking::kuiper::{
    kuiper_covariance, l7_model, neptune_longitude, paper_samples, stochastic_covariance,
    variation_in_paper_units, MassLaw, Reading,
};
use p9_2022_gomes_tracking::nbody::{Layout, D_X_AU, KUIPER_RING_RADII_AU};
use p9_2022_gomes_tracking::published::*;
use p9_core::constants::{EARTH_MASS_SOLAR, GM_MARS, GM_SUN};
use std::sync::OnceLock;

fn assert_ratio(label: &str, ours: f64, published: f64, tol: f64) {
    let ratio = ours / published;
    eprintln!("{label}: ours {ours:.4e}, published {published:.3e}, ratio {ratio:.3}");
    assert!((ratio - 1.0).abs() < tol, "{label}: ratio {ratio}");
}

/// The forecast at the default suite's step, and the Kuiper-belt covariance
/// of the adopted reading, built once.
fn shared() -> &'static (Forecast, SMatrix<f64, 5, 5>) {
    static SHARED: OnceLock<(Forecast, SMatrix<f64, 5, 5>)> = OnceLock::new();
    SHARED.get_or_init(|| {
        let system = SolarSystem::archived();
        let kuiper = kuiper_covariance(&system, &l7_model(), Reading::ADOPTED, paper_samples());
        (Forecast::build(&system, ForecastConfig::REDUCED), kuiper)
    })
}

/// A scenario's summary with the Kuiper-belt covariance added.
fn summary(scenario: &Scenario) -> SkySummary {
    let (forecast, kuiper) = shared();
    forecast
        .tidal(scenario)
        .with_added_covariance(kuiper)
        .summary(SKY_POINTS)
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

/// Tolerance on the minimum and median of a row of Table 4. The forecast
/// rests on inputs the paper does not print (the epochs and weights of
/// every observation, the nominal asteroid masses, the Kuiper-belt mass
/// law), so a row counts as reproduced when both are within 40%.
const TABLE_4_TOLERANCE: f64 = 0.40;

/// What the model gives for the maximum of each row, as a ratio to the
/// published one, and for the two sky fractions (per cent). The maxima sit
/// at the ecliptic poles and do not reproduce: see
/// `pole_is_limited_by_the_kuiper_ring_prior`.
const TABLE_4_OURS: [(usize, f64, [f64; 2]); 7] = [
    (0, 3.45, [93.9, 0.0]),
    (1, 3.06, [93.2, 0.0]),
    (2, 4.45, [94.5, 21.1]),
    (3, 3.01, [0.0, 0.0]),
    (4, 1.38, [91.9, 0.0]),
    (5, 9.52, [18.4, 0.0]),
    (13, 1.445, [100.0, 100.0]),
];

fn check_table_4(rows: &[(usize, SkySummary)]) {
    for ((index, ours), (expected_index, max_ratio, fractions)) in rows.iter().zip(TABLE_4_OURS) {
        assert_eq!(*index, expected_index);
        let (name, [min, median, max], published_fractions) = TABLE_4[*index];
        eprintln!(
            "{name}: ours {:.3} / {:.3} / {:.2}, {:.1}% / {:.1}%; published {min} / {median} / {max}, \
             {}% / {}%; ratios {:.2} / {:.2} / {:.2}",
            ours.min,
            ours.median,
            ours.max,
            100.0 * ours.f400,
            100.0 * ours.f800,
            published_fractions[0],
            published_fractions[1],
            ours.min / min,
            ours.median / median,
            ours.max / max
        );
        assert!(
            (ours.min / min - 1.0).abs() < TABLE_4_TOLERANCE,
            "{name}: minimum"
        );
        assert!(
            (ours.median / median - 1.0).abs() < TABLE_4_TOLERANCE,
            "{name}: median"
        );
        assert!(
            (ours.max / max / max_ratio - 1.0).abs() < 0.05,
            "{name}: maximum ratio {}",
            ours.max / max
        );
        assert!(
            (100.0 * ours.f400 - fractions[0]).abs() < 2.0,
            "{name}: f400"
        );
        assert!(
            (100.0 * ours.f800 - fractions[1]).abs() < 4.0,
            "{name}: f800"
        );
    }
}

/// Table 4, the seven rows that use no Trojan data: minimum / median /
/// maximum of sigma_M over the sky and the sky fractions with a 5-sigma
/// detection of 5 M_earth at 400 and 800 AU.
///
/// | row | published | ours |
/// |---|---|---|
/// | Nominal | 0.12 / 0.22 / 1.07, 99.2% / 4.8% | 0.126 / 0.169 / 3.69, 93.9% / 0.0% |
/// | ...published ranging | 0.12 / 0.24 / 1.27, 94.0% / 1.3% | 0.136 / 0.185 / 3.89, 93.2% / 0.0% |
/// | ...ranging through 2034 | 0.11 / 0.20 / 0.80, 100% / 8.1% | 0.118 / 0.159 / 3.56, 94.5% / 21.1% |
/// | Old only | 9.11 / 12.38 / 43.41, 0% / 0% | 5.94 / 8.48 / 130.6, 0% / 0% |
/// | ...+Juno/Cassini | 0.16 / 0.35 / 2.87, 87.3% / 0% | 0.153 / 0.216 / 3.96, 91.9% / 0% |
/// | ...+Mars | 1.16 / 1.54 / 4.23, 0% / 0% | 0.910 / 1.237 / 40.3, 18.4% / 0% |
/// | KBO floor | 0.053 / 0.066 / 0.071, 100% / 100% | 0.036 / 0.069 / 0.103, 100% / 100% |
///
/// REPRODUCES: every minimum and median, within 40% (ratios 0.62 to 1.13).
///
/// DOES NOT REPRODUCE: the maxima, which are at the ecliptic poles (3 to 10
/// times too large except for Old + Juno/Cassini, 1.38), and with them the
/// sky fractions that hang on the tail of the map: f400 of the nominal case
/// is 93.9% against 99.2%, and f800 is 0.0% against 4.8% because our
/// minimum, 0.126, is a hair above the 0.125 threshold that the paper's
/// 0.12 is a hair below. The asserted maxima and fractions are the model's.
#[test]
fn table_4_major_planet_rows() {
    let (forecast, kuiper) = shared();
    check_table_4(&table_4(forecast, kuiper));
}

/// Abstract: "we forecast a median uncertainty (over all sky positions) of
/// sigma_M = 0.22 M_earth", and Section 8: "sigma_M < 0.7 M_earth for a
/// single mass at 400 AU over 90% of the sky". Ours: 0.169 (ratio 0.77)
/// and 0.646 (ratio 0.92).
#[test]
fn nominal_median_and_ninety_percent_level() {
    let s = summary(&Scenario::nominal());
    assert_ratio(
        "nominal median",
        s.median,
        TABLE_4[ROW_NOMINAL].1[1],
        TABLE_4_TOLERANCE,
    );
    assert_ratio("nominal 90% level", s.p90, SIGMA_90_PERCENT, 0.15);
}

/// Section 5.3: "the J/C data are significantly more useful than the Mars
/// data, however their combination is needed", and Section 5.2.2 (Fig. 3):
/// the constraints are "only very weakly dependent on the accuracy of the
/// Mars ranging, but are more sensitive to the Juno/Cassini uncertainties".
///
/// The published medians are 12.38 (old), 1.54 (+Mars), 0.35 (+J/C), 0.22
/// (both): ratios 8.0, 4.4 and 1.6 from one to the next. Ours are 8.48,
/// 1.24, 0.216, 0.169: ratios 6.9, 5.7 and 1.3. The reduced forecast this
/// replaces had Mars ranging ahead of Juno/Cassini.
#[test]
fn juno_cassini_outweigh_mars() {
    let old = summary(&Scenario::old_only()).median;
    let mars = summary(&Scenario::old_mars()).median;
    let jc = summary(&Scenario::old_juno_cassini()).median;
    let both = summary(&Scenario::nominal()).median;
    eprintln!("medians: old {old:.2}, +Mars {mars:.3}, +J/C {jc:.3}, both {both:.3}");
    assert!(old > 5.0 * mars && mars > 4.0 * jc && jc > 1.2 * both);

    // Fig. 3: errors of one or the other multiplied by 100.
    let jc_degraded = summary(&Scenario::degraded(100.0, 1.0)).median;
    let mars_degraded = summary(&Scenario::degraded(1.0, 100.0)).median;
    eprintln!("nominal {both:.3}; J/C x100 {jc_degraded:.3}; Mars x100 {mars_degraded:.3}");
    assert!((mars_degraded / both - 1.15).abs() < 0.1);
    assert!((jc_degraded / both - 4.2).abs() < 0.4);
}

/// Mars ranging is held back by the asteroid masses: with the 343 masses
/// fixed, Old + Mars improves eightfold, from a median of 1.24 to 0.15
/// M_earth, while Old + Juno/Cassini gains a factor 1.4 (0.216 to 0.15).
#[test]
fn asteroid_masses_hold_back_mars_ranging() {
    let (forecast, kuiper) = shared();
    let tide = forecast.layout().tide();
    let fixed = |scenario: &Scenario| {
        forecast
            .tidal_with(scenario, |c| !(Layout::ASTEROID..=tide).contains(&c))
            .with_added_covariance(kuiper)
            .summary(SKY_POINTS)
            .median
    };
    let mars = (
        summary(&Scenario::old_mars()).median,
        fixed(&Scenario::old_mars()),
    );
    let jc = (
        summary(&Scenario::old_juno_cassini()).median,
        fixed(&Scenario::old_juno_cassini()),
    );
    eprintln!(
        "Old + Mars: {:.3} -> {:.3} with asteroid masses fixed",
        mars.0, mars.1
    );
    eprintln!("Old + J/C:  {:.3} -> {:.3}", jc.0, jc.1);
    assert!((mars.0 / mars.1 - 8.1).abs() < 0.8);
    assert!((jc.0 / jc.1 - 1.42).abs() < 0.15);
}

/// Section 5.4: in every case but the KBO floor "the pole is the weak
/// spot". Ours too, and for a stated reason: well inside it, a ring of mass
/// m and radius R is a polar Planet X with `M / d^3 = -m / (2 R^3)`, so the
/// 0.5e-2 M_earth priors on the rings at 39.5 and 43 AU are worth 2.6 and
/// 2.0 M_earth at 400 AU, 3.3 together, and the data do not tell ring from
/// planet any better. The nominal maximum, 3.69, is that number.
///
/// This is where Table 4 is not reproduced: the paper's nominal maximum is
/// 1.07, below what its own ring priors allow unless ranging separates a
/// ring from a tide through the ring's (r/R)^4 term, 7% of the signal at
/// Saturn. With the ring masses held fixed our polar value is 0.98.
#[test]
fn pole_is_limited_by_the_kuiper_ring_prior() {
    let (forecast, kuiper) = shared();
    let nominal = Scenario::nominal();
    let s = summary(&nominal);
    assert!(s.max_latitude_deg.abs() > 85.0, "{}", s.max_latitude_deg);

    let from_prior = KUIPER_RING_RADII_AU
        .iter()
        .map(|r| (0.5 * KUIPER_RING_PRIOR_EARTH * (D_X_AU / r).powi(3)).powi(2))
        .sum::<f64>()
        .sqrt();
    eprintln!(
        "polar sigma_M {:.2}; ring priors alone {from_prior:.2}",
        s.max
    );
    assert!((from_prior - 3.3).abs() < 0.05);
    assert!((s.max / from_prior - 1.12).abs() < 0.05);

    let rings_fixed = forecast
        .tidal_with(&nominal, |c| {
            !(Layout::KUIPER_RING..Layout::ASTEROID).contains(&c)
        })
        .with_added_covariance(kuiper);
    let pole = rings_fixed.sigma_m(&Vector3::z());
    eprintln!("with the ring masses fixed: {pole:.2} (published maximum 1.07)");
    assert!((pole - 0.98).abs() < 0.06);
}

/// Table 4, "KBO floor": 0.053 / 0.066 / 0.071 M_earth. Ours is
/// 0.036 / 0.069 / 0.103 (ratios 0.68, 1.05, 1.45: the minimum and median
/// are within the 40% of the other rows, the maximum is not), and as in
/// Section 5.4
/// "a polar Planet X is better constrained in this case than one in the
/// ecliptic plane".
///
/// The floor rests on a reading of Section 3.3 (see the `kuiper` module).
/// The paper's one check, variations "of the order of 1e-3 M_CFEPS /
/// (40 AU)^3", is not met by the adopted reading: 1.0e-2 in the plane.
/// Sharing the mass equally instead gives 3.8e-3, a floor of 0.020 / 0.040
/// / 0.070 and a nominal median of 0.112 instead of 0.169.
#[test]
fn kbo_floor() {
    let (_, kuiper) = shared();
    let floor = TidalFisher::from_covariance(kuiper);
    let s = floor.summary(SKY_POINTS);
    let (_, [min, median, max], _) = TABLE_4[13];
    assert_ratio("KBO floor minimum", s.min, min, TABLE_4_TOLERANCE);
    assert_ratio("KBO floor median", s.median, median, TABLE_4_TOLERANCE);
    eprintln!("KBO floor maximum: ratio {:.3}", s.max / max);
    assert!((s.max / max / 1.445 - 1.0).abs() < 0.05);
    assert!(floor.sigma_m(&Vector3::z()) < floor.sigma_m(&Vector3::x()));

    let system = SolarSystem::archived();
    let longitude = neptune_longitude(&system);
    let model = l7_model();
    let variation = |masses: MassLaw| {
        let reading = Reading {
            masses,
            ..Reading::ADOPTED
        };
        let (tensor, _) = stochastic_covariance(&model, reading, longitude, 101);
        variation_in_paper_units(&tensor).0
    };
    let (adopted, equal) = (variation(MassLaw::FixedAlbedo), variation(MassLaw::Equal));
    eprintln!("in-plane variations: {adopted:.1e} (10^-0.6H), {equal:.1e} (equal masses)");
    assert!((0.7e-2..1.5e-2).contains(&adopted));
    assert!((2.5e-3..5.0e-3).contains(&equal));
}

/// Section 3.2 gives the prior on the solar J2 as "sigma_J2 = 0.05" with no
/// exponent. It does not matter which reading is taken: with J2 held fixed
/// altogether the nominal median changes by less than 5%.
#[test]
fn j2_prior_reading_does_not_matter() {
    let (forecast, kuiper) = shared();
    let nominal = Scenario::nominal();
    let fixed = forecast
        .tidal_with(&nominal, |c| c != Layout::J2)
        .with_added_covariance(kuiper)
        .summary(SKY_POINTS)
        .median;
    let free = summary(&nominal).median;
    eprintln!("nominal median: {free:.4}; with J2 fixed {fixed:.4}");
    assert!((fixed / free - 1.0).abs() < 0.05);
}

/// The paper-scale run: the same forecast at the half-day step. It must
/// give the table of the default suite.
#[test]
#[ignore = "about 3 minutes: the forecast at a half-day step"]
fn table_4_at_the_paper_step() {
    let system = SolarSystem::archived();
    let (coarse, kuiper) = shared();
    let fine = Forecast::build(&system, ForecastConfig::PAPER);
    let rows = table_4(&fine, kuiper);
    check_table_4(&rows);
    for ((_, a), (_, b)) in rows.iter().zip(table_4(coarse, kuiper)) {
        assert!((a.median / b.median - 1.0).abs() < 0.02);
        assert!((a.min / b.min - 1.0).abs() < 0.06);
        assert!((a.max / b.max - 1.0).abs() < 0.02);
    }
}
