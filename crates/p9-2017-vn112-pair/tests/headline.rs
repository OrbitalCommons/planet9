//! Headline numbers of de León et al. (2017), arXiv:1701.02534.

use p9_2017_binary_stripping::pair::{
    RF98_BARYCENTRIC, RF98_HELIOCENTRIC, VN112_BARYCENTRIC, VN112_HELIOCENTRIC,
};
use p9_2017_vn112_pair::{
    aphelion, mean_and_sd, published_follow_up, separations, Orbit, PUBLISHED_2016_AUG,
    PUBLISHED_NEW, PUBLISHED_NEW_SIGMA, PUBLISHED_Q, PUBLISHED_SLOPE_RF98, PUBLISHED_SLOPE_VN112,
    RF98_2016_AUG, RF98_NEW, SLOPES_RF98, SLOPES_VN112, VN112,
};

/// The improved 2013 RF98 orbit this paper prints in §3.3 is the 2013 RF98
/// heliocentric column of the follow-up's Table 1, digit for digit.
#[test]
fn new_rf98_orbit_is_the_follow_up_heliocentric_column() {
    assert_eq!(RF98_NEW, Orbit::from(RF98_HELIOCENTRIC));
}

/// §3.3 with both orbits at epoch 2457800.5 JD, heliocentric (474640 from
/// Table 1 of arXiv:1709.06813): perihelia 14.2°, poles 4.056°, velocities
/// 14.1°. Ours 14.187°, 4.0557°, 14.062°. Tolerance: half a unit in the
/// last printed digit, i.e. each value rounds to the published one.
#[test]
fn new_orbit_separations_at_common_epoch() {
    let ours = separations(&VN112_HELIOCENTRIC.into(), &RF98_NEW);
    eprintln!("common epoch, heliocentric: {ours:.4?}; published {PUBLISHED_NEW:?}");
    for (k, half_digit) in [(0, 0.05), (1, 0.0005), (2, 0.05)] {
        assert!(
            (ours[k] - PUBLISHED_NEW[k]).abs() < half_digit,
            "k={k} ours {:.4}",
            ours[k]
        );
        assert!((ours[k] - PUBLISHED_NEW[k]).abs() < PUBLISHED_NEW_SIGMA[k]);
    }
}

/// The barycentric columns of the same table give poles 4.0589°: outside
/// this paper's rounding (4.056°) but the follow-up's own figure (4.059° ±
/// 0.003°). The published 4.056° therefore came from heliocentric elements.
/// The follow-up's perihelion and velocity figures (14.1°) are met only to
/// 0.11° by either column (ours 14.19°/14.06° and 14.21°/14.08°).
#[test]
fn barycentric_elements_give_the_follow_up_pole_separation() {
    let bary = separations(&VN112_BARYCENTRIC.into(), &RF98_BARYCENTRIC.into());
    let follow_up = published_follow_up();
    eprintln!("common epoch, barycentric: {bary:.4?}; follow-up {follow_up:?}");
    assert!((bary[1] - follow_up[1]).abs() < 0.0005);
    assert!((bary[1] - PUBLISHED_NEW[1]).abs() > 0.0005);
    let helio = separations(&VN112_HELIOCENTRIC.into(), &RF98_NEW);
    assert!((helio[1] - follow_up[1]).abs() > 0.0005);
    for k in [0, 2] {
        assert!((bary[k] - follow_up[k]).abs() < 0.12);
        assert!((helio[k] - follow_up[k]).abs() < 0.12);
    }
}

/// The only 474640 elements this paper prints (footnote 1) are at
/// 2457600.5 JD, 200 d before the new 2013 RF98 orbit. Mixing the two
/// epochs gives poles 4.0646°, 2.9σ above the published 4.056° ± 0.003°;
/// perihelia (14.25°) and velocities (14.13°) stay inside their 0.6°
/// errors. Kept to record what the earlier comparison measured.
#[test]
fn mixed_epoch_elements_miss_the_pole_separation() {
    let ours = separations(&VN112, &RF98_NEW);
    eprintln!("mixed epochs: {ours:.4?}");
    assert!((ours[1] - 4.0646).abs() < 0.0005, "ours {:.4}", ours[1]);
    assert!(ours[1] > PUBLISHED_NEW[1] + 2.0 * PUBLISHED_NEW_SIGMA[1]);
    for k in [0, 2] {
        assert!((ours[k] - PUBLISHED_NEW[k]).abs() < PUBLISHED_NEW_SIGMA[k]);
    }
}

/// §1: poles 4.1° with the 2016 August orbits. Tolerance 0.05°: the
/// published value has one decimal.
#[test]
fn aug2016_pole_separation() {
    let ours = separations(&VN112, &RF98_2016_AUG)[1];
    assert!(
        (ours - PUBLISHED_2016_AUG[1]).abs() < 0.05,
        "ours {ours:.3}"
    );
}

/// §1: perihelia 9.8° and velocities 9.5° with the 2016 August orbits.
/// NOT reproduced at the printed precision: ours 10.25° (ratio 1.046) and
/// 10.15° (ratio 1.069). Footnote 2 rounds ω of 2013 RF98 to 316° ± 6°, so
/// the printed elements cannot pin these to better than ~1°. Asserted
/// within 1° and that ours is high, as computed.
#[test]
fn aug2016_perihelion_and_velocity_separation() {
    let ours = separations(&VN112, &RF98_2016_AUG);
    for k in [0, 2] {
        let d = ours[k] - PUBLISHED_2016_AUG[k];
        assert!(d > 0.0 && d < 1.0, "k={k} ours {:.3}", ours[k]);
    }
}

/// §1: Q = 589 au vs 577 au. Tolerance 1 au: a for 2013 RF98 is printed to
/// the whole au.
#[test]
fn aphelion_distances() {
    assert!((aphelion(&VN112) - PUBLISHED_Q[0]).abs() < 1.0);
    assert!((aphelion(&RF98_2016_AUG) - PUBLISHED_Q[1]).abs() < 1.0);
}

/// Table 1: mean slopes 12 ± 2 and 15 ± 2 %/0.1 µm. Tolerance 0.5 on both
/// mean and SD: the published values are rounded to integers.
#[test]
fn mean_spectral_slopes() {
    for (slopes, (pm, ps)) in [
        (&SLOPES_VN112[..], PUBLISHED_SLOPE_VN112),
        (&SLOPES_RF98[..], PUBLISHED_SLOPE_RF98),
    ] {
        let (m, s) = mean_and_sd(slopes);
        assert!((m - pm).abs() <= 0.5, "mean {m}");
        assert!((s - ps).abs() <= 0.5, "sd {s}");
    }
}
