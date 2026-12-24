//! Headline numbers of de León et al. (2017), arXiv:1701.02534.

use p9_2017_vn112_pair::{
    aphelion, mean_and_sd, separations, PUBLISHED_2016_AUG, PUBLISHED_NEW, PUBLISHED_NEW_SIGMA,
    PUBLISHED_Q, PUBLISHED_SLOPE_RF98, PUBLISHED_SLOPE_VN112, RF98_2016_AUG, RF98_NEW, SLOPES_RF98,
    SLOPES_VN112, VN112,
};

/// §3.3: perihelion directions 14.2° ± 0.6°. Tolerance: the published 1σ.
#[test]
fn new_orbit_perihelion_separation() {
    let ours = separations(&VN112, &RF98_NEW)[0];
    assert!(
        (ours - PUBLISHED_NEW[0]).abs() < PUBLISHED_NEW_SIGMA[0],
        "ours {ours:.3}"
    );
}

/// §3.3: velocities at perihelion 14.1° ± 0.6°. Tolerance: the published 1σ.
#[test]
fn new_orbit_velocity_separation() {
    let ours = separations(&VN112, &RF98_NEW)[2];
    assert!(
        (ours - PUBLISHED_NEW[2]).abs() < PUBLISHED_NEW_SIGMA[2],
        "ours {ours:.3}"
    );
}

/// §3.3: orbital poles 4.056° ± 0.003°. Ours is 4.065° (ratio 1.002), 2.9σ
/// above the formal error: the two orbits are printed at different epochs
/// (2457600.5 vs 2457800.5 JD) and rounded. Asserted at 0.015° (the size of
/// the epoch/rounding effect), and pinned high so a change is noticed.
#[test]
fn new_orbit_pole_separation() {
    let ours = separations(&VN112, &RF98_NEW)[1];
    assert!((ours - PUBLISHED_NEW[1]).abs() < 0.015, "ours {ours:.4}");
    assert!(ours > PUBLISHED_NEW[1] + 2.0 * PUBLISHED_NEW_SIGMA[1]);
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
