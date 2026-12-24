//! Headline reproduction of Iorio (2013), arXiv:1301.3831.
//!
//! The paper's numbers are of two kinds: curves in figures, which we read to
//! a few per cent, and round figures in the text ("1 km", "about 1.2 km",
//! "about 10 m") for orbital geometries it does not give. The first kind is
//! held to the reading error, the second to the range the model spans.

use p9_2013_iorio_new_horizons::published::*;
use p9_2013_iorio_new_horizons::{distance_for_signal, range_signal, Perturber, SunModel};
use p9_core::constants::{EARTH_MASS_SOLAR, MASS_JUPITER_SOLAR};

const ROCK: f64 = ROCK_ICE_MASS_EARTH * EARTH_MASS_SOLAR;
const TYCHE: f64 = TYCHE_MASS_JUPITER * MASS_JUPITER_SOLAR;

fn end_m(px: &Perturber, sun: SunModel) -> f64 {
    range_signal(px, sun, SPAN_YEARS).last_m()
}

fn p2p_m(px: &Perturber, sun: SunModel) -> f64 {
    range_signal(px, sun, SPAN_YEARS).peak_to_peak_m()
}

/// Fig. A: the six range curves for 0.7 M_earth at 4,500 au end where the
/// paper's do, with the Sun pinned. Tolerance 0.3 m: 0.2 m of reading error
/// plus the difference between today's Horizons trajectory for New Horizons
/// and the 2013 prediction the paper started from.
#[test]
fn fig_a_reproduces_with_the_sun_pinned() {
    for (f, end_pub) in FIG_A_END_M {
        let px = Perturber::fig_a(ROCK, ROCK_ICE_DISTANCE_AU, f);
        let ours = end_m(&px, SunModel::Pinned);
        eprintln!("Fig. A f_X = {f}: ours {ours:.2} m, published {end_pub}");
        assert!(
            (ours - end_pub).abs() < 0.3,
            "f_X = {f}: {ours} vs {end_pub}"
        );
    }
}

/// Section 2.1: "peak-to-peak amplitudes are as large as about 10 m" at
/// 4,500 au. Over the six panels of Fig. A the pinned model spans 3.9-11.0 m.
#[test]
fn rock_ice_at_4500_au_gives_about_10_m() {
    let amplitudes: Vec<f64> = FIG_A_END_M
        .iter()
        .map(|(f, _)| {
            p2p_m(
                &Perturber::fig_a(ROCK, ROCK_ICE_DISTANCE_AU, *f),
                SunModel::Pinned,
            )
        })
        .collect();
    eprintln!("peak-to-peak over Fig. A panels: {amplitudes:.2?} m");
    let largest = amplitudes.iter().copied().fold(0.0, f64::max);
    assert!(
        (largest / RANGE_ACCURACY_M - 1.0).abs() < 0.2,
        "largest {largest}"
    );
}

/// Fig. F: 5 M_J at 60,000 au ends near -140 m for f_X = 0 (read to 5 m).
/// The text's "of the order of 10 m or so" for the same case is 14 times
/// smaller than the paper's own figure and than the model.
#[test]
fn fig_f_reproduces_and_contradicts_the_text() {
    let px = Perturber::fig_a(TYCHE, TYCHE_DISTANCE_AU, 0.0);
    let ours = end_m(&px, SunModel::Pinned);
    eprintln!("Fig. F f_X = 0: ours {ours:.1} m, published {FIG_F_END_F0_M}");
    assert!((ours - FIG_F_END_F0_M).abs() < 8.0);
    assert!(p2p_m(&px, SunModel::Pinned) > 10.0 * RANGE_ACCURACY_M);
}

/// Section 2.2: 1 M_J at 10,000 au gives 1 km and 5 M_J at 20,000 au about
/// 1.2 km; a Sun-like star gives about 10 m at 3e6 au. For the Fig. A
/// geometry with f_X = 0 (the geometry is not stated) the pinned model gives
/// 1.02 km, 1.28 km and 11.9 m: ratios 1.02, 1.07, 1.19. 20% covers the
/// single-figure rounding of the published values.
#[test]
fn text_amplitudes_follow_the_direct_term() {
    for (label, mass, a_au, published) in [
        (
            "1 M_J at 10,000 au",
            MASS_JUPITER_SOLAR,
            10_000.0,
            JUPITER_AT_10K_AU_M,
        ),
        ("5 M_J at 20,000 au", TYCHE, 20_000.0, TYCHE_AT_20K_AU_M),
        (
            "1 M_sun at 3e6 au",
            1.0,
            SUN_LIKE_DISTANCE_AU,
            RANGE_ACCURACY_M,
        ),
    ] {
        let ours = p2p_m(&Perturber::fig_a(mass, a_au, 0.0), SunModel::Pinned);
        eprintln!(
            "{label}: ours {ours:.1} m, published {published}, ratio {:.2}",
            ours / published
        );
        assert!((ours / published - 1.0).abs() < 0.2, "{label}: {ours}");
    }
}

/// The published triplet (0.7 M_earth, 4,500 au), (5 M_J, 20,000 au -> 1.2
/// km), (1 M_sun, 3e6 au) is an m/d^2 sequence, not the m/d^3 of a tide: the
/// solar-mass distance for 10 m is 3.3e6 au with the Sun pinned (ratio 1.09
/// to the paper) and 8.7e4 au with the Sun free (ratio 0.03).
#[test]
fn sun_like_distance_separates_the_two_models() {
    let px = Perturber::fig_a(1.0, 1.0e4, 0.0);
    let d = |sun| distance_for_signal(&px, sun, SPAN_YEARS, RANGE_ACCURACY_M, (1.0e3, 1.0e8));
    let (pinned, free) = (d(SunModel::Pinned), d(SunModel::FreeFalling));
    eprintln!(
        "1 M_sun, 10 m: pinned {pinned:.3e} au (x{:.2}), free {free:.3e} au (x{:.3}); published {SUN_LIKE_DISTANCE_AU:.0e}",
        pinned / SUN_LIKE_DISTANCE_AU,
        free / SUN_LIKE_DISTANCE_AU
    );
    assert!((pinned / SUN_LIKE_DISTANCE_AU - 1.09).abs() < 0.05);
    assert!((free / SUN_LIKE_DISTANCE_AU - 0.029).abs() < 0.003);
}

/// The headline bounds, "PX could not be located at less than about 4,500
/// au (0.7 M_earth) or 60,000 au (5 M_J)", against the distance at which the
/// model's peak-to-peak signal is 10 m (Fig. A geometry, f_X = 0):
///
/// * Sun pinned: 4,720 au (ratio 1.05) and 226,000 au (ratio 3.8). The
///   first reproduces; the second does not, and is the Fig. F discrepancy
///   again.
/// * Sun free-falling, i.e. the tide alone: 1,100 au (ratio 0.25) and
///   14,700 au (ratio 0.24).
#[test]
fn ten_metre_distances() {
    let d = |mass, sun| {
        distance_for_signal(
            &Perturber::fig_a(mass, 1.0e3, 0.0),
            sun,
            SPAN_YEARS,
            RANGE_ACCURACY_M,
            (200.0, 1.0e7),
        )
    };
    let rock_pinned = d(ROCK, SunModel::Pinned);
    let tyche_pinned = d(TYCHE, SunModel::Pinned);
    let rock_free = d(ROCK, SunModel::FreeFalling);
    let tyche_free = d(TYCHE, SunModel::FreeFalling);
    eprintln!(
        "0.7 M_earth: pinned {rock_pinned:.0} au, free {rock_free:.0} au, published {ROCK_ICE_DISTANCE_AU}"
    );
    eprintln!(
        "5 M_J: pinned {tyche_pinned:.0} au, free {tyche_free:.0} au, published {TYCHE_DISTANCE_AU}"
    );
    assert!((rock_pinned / ROCK_ICE_DISTANCE_AU - 1.05).abs() < 0.03);
    assert!((tyche_pinned / TYCHE_DISTANCE_AU - 3.77).abs() < 0.1);
    assert!((rock_free / ROCK_ICE_DISTANCE_AU - 0.245).abs() < 0.01);
    assert!((tyche_free / TYCHE_DISTANCE_AU - 0.244).abs() < 0.01);
}

/// With the Sun allowed to fall toward PX the 4,500 au signal of Fig. A is
/// the tide alone: under 0.2 m in every panel, at least 50 times below the
/// published curves.
#[test]
fn consistent_frame_leaves_only_the_tide() {
    for (f, end_pub) in FIG_A_END_M {
        let px = Perturber::fig_a(ROCK, ROCK_ICE_DISTANCE_AU, f);
        let tide = p2p_m(&px, SunModel::FreeFalling);
        eprintln!("f_X = {f}: tidal peak-to-peak {tide:.3} m (published end {end_pub} m)");
        assert!(tide < 0.2, "f_X = {f}: {tide}");
    }
}

/// Section 2.1: 0.7 M_earth at 100-175 au gives 1.5-7 km. For the Fig. A
/// geometry with f_X = 0 the pinned model gives 13.7 km at 100 au and 5.3 km
/// at 175 au: the far end is inside the published range, the near end is
/// 2-9 times above it. The paper does not say which geometries the range
/// covers. Either way the signal is kilometres, which is the paper's point.
#[test]
fn nearby_rock_ice_planet_gives_kilometres() {
    let at = |a_au| p2p_m(&Perturber::fig_a(ROCK, a_au, 0.0), SunModel::Pinned);
    let (near, far) = (at(ROCK_ICE_NEAR_AU.0), at(ROCK_ICE_NEAR_AU.1));
    eprintln!(
        "0.7 M_earth: {near:.0} m at 100 au, {far:.0} m at 175 au; published {:?}",
        ROCK_ICE_NEAR_SIGNAL_M
    );
    assert!((far / 5300.0 - 1.0).abs() < 0.02);
    assert!((near / 13_709.0 - 1.0).abs() < 0.02);
    assert!(far > ROCK_ICE_NEAR_SIGNAL_M.0 && far < ROCK_ICE_NEAR_SIGNAL_M.1);
}

/// Fig. D: the omega_X = 0 and 180 deg panels swing by 150 km while their
/// neighbours stay within 8 m. DOES NOT REPRODUCE: both models give metres
/// for those two geometries.
#[test]
fn fig_d_outlier_panels_do_not_reproduce() {
    for peri_deg in [0.0, 180.0] {
        let px = Perturber::new(ROCK, ROCK_ICE_DISTANCE_AU, 0.07, 120.0, 60.0, peri_deg, 0.0);
        let ours = p2p_m(&px, SunModel::Pinned);
        eprintln!(
            "Fig. D omega_X = {peri_deg}: ours {ours:.2} m, published about {FIG_D_OUTLIER_M}"
        );
        assert!(ours < 15.0);
        assert!(p2p_m(&px, SunModel::FreeFalling) < 1.0);
    }
}
