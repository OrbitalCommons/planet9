//! The paper's headline numbers against the reproduction. Where the two
//! disagree the test pins what the model gives, and the comment the ratio.

use nalgebra::{Rotation3, Vector3};
use p9_2002_cometary_biases::bands::{
    chance, narrowest_zone, Band, Estimate, CASES, SIXTH_LUNE, SIXTH_ZONE,
};
use p9_2002_cometary_biases::catalogue::{murray_1a, MATESE, MURRAY, MURRAY_ORIGINAL};
use p9_2002_cometary_biases::clones::{parent_population, run, visible, Setup, Start};
use p9_2002_cometary_biases::isotropy::{chance_of_amplitude, TABLE_2};
use p9_core::coords::sky::{angular_distance, ecliptic_to_galactic_matrix};

/// Within four standard errors of `expected`, a long-run value of the same
/// estimate.
fn assert_near(got: Estimate, expected: f64) {
    assert!(
        (got.p - expected).abs() < 4.0 * got.err,
        "{} +- {}, expected {expected}",
        got.p,
        got.err
    );
}

/// Table 2's last column follows from its `N` and `R` to the printed digits.
#[test]
fn table_2_probabilities() {
    for row in TABLE_2 {
        let p = chance_of_amplitude(row.amplitude, row.n);
        assert!((p - row.chance).abs() < 0.0005, "{}: {p}", row.sample);
    }
}

/// Sec. 4.1 quotes ~6e-4 for 13 of 13 within 30 degrees of a great circle and
/// ~0.044 for 14 of 14 within 45 degrees of "any great circle". Neither
/// reproduces: allowing any circle gives 0.027 and 0.55, 45 and 12 times the
/// published values. A coarse search over 6000 poles, independent of this
/// code, gave lower bounds of 0.021 and 0.51. A circle fixed in advance gives
/// 1.2e-4 and 7.8e-3, so the published values lie between the two cases. The
/// paper does not describe the calculation.
#[test]
fn murray_great_circle_chance() {
    let zone = |deg: f64| Band::Zone {
        half_width: deg.to_radians(),
    };
    assert_near(chance(zone(30.0), 13, 13, 50_000, 11), 0.0268);
    assert_near(chance(zone(45.0), 14, 14, 20_000, 12), 0.548);
    assert!(0.5f64.powi(13) < CASES[0].published);
    assert!(0.5f64.powi(7) < CASES[1].published);
}

/// Sec. 4.2, class 1A comets: 24 of 51, ~1.5e-3. Reproduces with a band of even
/// width (1.47e-3). Published to two digits, so 25% allows for its rounding and
/// for the Monte Carlo error here (8%).
#[test]
fn matese_class_1a_chance() {
    let e = chance(SIXTH_ZONE, 24, 51, 100_000, 13);
    assert!((e.p / 1.5e-3 - 1.0).abs() < 0.25, "{}", e.p);
}

/// Sec. 4.2, the larger samples: 33 of 88, ~1.4e-2, and 28 of 83, ~8.2e-2. A
/// band of even width gives 0.5 and 2.1 times these.
#[test]
fn matese_larger_samples_chance() {
    assert_near(chance(SIXTH_ZONE, 33, 88, 10_000, 14), 0.0070);
    assert_near(chance(SIXTH_ZONE, 28, 83, 10_000, 15), 0.168);
}

/// The comets were selected in a longitude band, which narrows to a point at
/// each pole. Searching over that shape instead makes the 1A excess 8 times
/// likelier by chance than published.
#[test]
fn matese_longitude_band_is_less_significant() {
    assert_near(chance(SIXTH_LUNE, 24, 51, 10_000, 16), 0.0125);
}

/// The same for the larger samples: 4 and 7 times the published values.
#[test]
#[ignore = "about 15 CPU-minutes"]
fn matese_longitude_band_larger_samples() {
    assert_near(chance(SIXTH_LUNE, 33, 88, 20_000, 17), 0.056);
    assert_near(chance(SIXTH_LUNE, 28, 83, 20_000, 18), 0.580);
}

/// Counts and cuts the text states for Tables 3 and 4, and agreement between
/// the two printed coordinate systems, which guards the transcription.
#[test]
fn tables_match_the_text() {
    assert_eq!(murray_1a().len(), 14);
    for c in &MURRAY {
        // Table 3's cut, 30000 to 50000 au; 1/a is printed to two digits.
        assert!((30_000.0..=50_100.0).contains(&c.aphelion()), "{}", c.name);
    }
    for c in &MATESE {
        assert!((120.0..=150.0).contains(&c.l) || (300.0..=330.0).contains(&c.l));
    }
    assert_eq!(MATESE.iter().filter(|c| c.inv_a < 100.0).count(), 33);
    // The printed ecliptic longitudes are for equinox 1950, 0.70 degrees of
    // precession short of the J2000 frame. C/1946 C1 is a misprint: its
    // galactic direction gives lambda = 332, not 322.
    let precession = Rotation3::from_axis_angle(&Vector3::z_axis(), 0.698f64.to_radians());
    for c in MURRAY.iter().chain(&MATESE) {
        let j2000 = precession * c.ecliptic();
        let off =
            angular_distance(&(ecliptic_to_galactic_matrix() * j2000), &c.galactic()).to_degrees();
        if c.name == "C/1946 C1" {
            assert!((6.0..7.0).contains(&off), "{} off by {off} deg", c.name);
        } else {
            assert!(off < 0.2, "{} off by {off} deg", c.name);
        }
    }
}

/// Sec. 4.1: the 14 class 1A comets need a band 45 degrees either side of a
/// great circle, where Murray's fitted within 30.
#[test]
fn murray_band_widens_with_new_comets() {
    let original: Vec<Vector3<f64>> = MURRAY[..MURRAY_ORIGINAL]
        .iter()
        .map(|c| c.ecliptic())
        .collect();
    let (before, after) = (
        narrowest_zone(&original).to_degrees(),
        narrowest_zone(&murray_1a()).to_degrees(),
    );
    assert!(before < 30.0, "{before}");
    assert!(after > 30.0 && after < 45.0, "{after}");
}

/// Sec. 4.2: 19 clones in the planet's plane reach q < 5 au and none out of
/// it. Here 9 to 14 do, depending on where on their orbits the clones start,
/// which the paper does not say; 0.5 to 0.7 times published. The range was the
/// same at 1600 steps per orbit. The bounds are those counts widened by about
/// one Poisson standard deviation.
#[test]
fn only_in_plane_clones_become_visible() {
    for start in [Start::Perihelion, Start::Random(1)] {
        let clones = run(Setup {
            steps_per_orbit: 400.0,
            start,
            stride: 1,
        });
        let n = visible(&clones, true);
        assert!((6..=18).contains(&n), "{start:?}: {n}");
        assert_eq!(visible(&clones, false), 0);
    }
}

/// Sec. 4.2: one discovery per 10 years at a ~0.1% chance needs ~3e9 comets.
#[test]
fn parent_population_arithmetic() {
    assert!((parent_population(10.0, 1e-3) / 3e9 - 1.0).abs() < 1e-9);
    // With the unrounded 19 of 20000 clones: 3.2e9, the same to one digit.
    assert!((parent_population(10.0, 19.0 / 20_000.0) / 3e9 - 1.0).abs() < 0.1);
}
