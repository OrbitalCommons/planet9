//! Headline numbers of Lykawka, Bernardinelli & Horner (2026),
//! arXiv:2611.39197, Table 2, against the secular scattered-disk model of
//! this crate.
//!
//! "Reproduced" means: a fraction within ±10 percentage points of the
//! published median, or a ratio/length within a factor 0.75-1.33. The paper
//! reports medians over 6-10 co-added runs of ~140,000 particles with
//! migration and full N-body scattering; our model is orbit-averaged with a
//! fixed-a scattered disk, so the tolerance is wide and misses are expected
//! where Neptune's scattering (absent here) matters. Misses are asserted at
//! what the model gives, with the ratio to the published value in the
//! comment.
//!
//! The default tests run 150 particles per model (all five models together
//! take about 45 s on 20 cores, computed once and shared); the `#[ignore]`d
//! `paper_scale_*` tests run 1000 particles per model (about 5 min on 20
//! cores). The model is deterministic for a fixed seed, but the strongly
//! perturbed particles are chaotic, so the reduced-scale bands are wide
//! enough to absorb Poisson noise (~60 objects per model).

use std::sync::OnceLock;

use p9_2026_earth_class::model::DistantStats;
use p9_2026_earth_class::published::{
    Table2Row, CONTROL_GM, F_S_I30_INTRINSIC_MIN, PX2_11, PX2_5, PX2_7, PX2_8,
};
use p9_2026_earth_class::{reproduce_row, N_FULL, N_REDUCED};

fn reduced() -> &'static [DistantStats; 5] {
    static CELL: OnceLock<[DistantStats; 5]> = OnceLock::new();
    CELL.get_or_init(|| {
        [CONTROL_GM, PX2_5, PX2_7, PX2_8, PX2_11].map(|row| reproduce_row(&row, N_REDUCED))
    })
}

fn full() -> &'static [DistantStats; 5] {
    static CELL: OnceLock<[DistantStats; 5]> = OnceLock::new();
    CELL.get_or_init(|| {
        [CONTROL_GM, PX2_5, PX2_7, PX2_8, PX2_11].map(|row| reproduce_row(&row, N_FULL))
    })
}

fn within(x: f64, lo: f64, hi: f64, what: &str, row: &Table2Row) {
    assert!(
        (lo..=hi).contains(&x),
        "{} {what}: ours {x:.3} outside [{lo}, {hi}]",
        row.label
    );
}

// ---------------------------------------------------------------- control

/// Control-GM: F_ext = 0.5% (Table 2). Ours: 0.0% (N = 150), 0.1%
/// (N = 1000). Reproduced (within 1 pp). r_sca/det = 3.7 (Table 2) is NOT
/// reproduced: our control makes no detached objects at all (r = inf at
/// N = 150, 985 at N = 1000), because the paper's control detaches objects
/// through Neptune's resonances and vZLK cycling during migration, which an
/// orbit-averaged J2 field cannot do.
#[test]
fn control_has_no_extreme_or_detached_population() {
    let s = &reduced()[0];
    within(s.f_ext, 0.0, CONTROL_GM.f_ext + 0.01, "F_ext", &CONTROL_GM);
    assert!(s.n_detached <= 1, "control detached = {}", s.n_detached);
}

// Control-GM F_hi = 3.0% (Table 2) is deliberately untested: our control
// keeps every particle's inclination (the averaged giant-planet field
// conserves it), so its F_hi (0.2% at N = 1000) is just the i > 45° tail of
// the σ = 15° half-normal starting disk, an input rather than a model output.

// ---------------------------------------------------------------- PX2 #7

/// PX2 #7 (2 M⊕, a = 350 au, q = 200 au, i = 1°): r_sca/det = 0.32
/// (Table 2). Ours: 0.66 (N = 150), 1.12 (N = 1000): NOT reproduced (ratio
/// 3.5 at paper scale). Planet X2 does create the detached population the
/// control lacks, but the scattered population here is never eroded by
/// Neptune (no a-diffusion), so the ratio stays near 1 rather than 0.3.
#[test]
fn px2_7_scattered_to_detached_ratio() {
    let s = &reduced()[2];
    within(s.r_sca_det, 0.4, 1.6, "r_sca/det", &PX2_7);
}

/// PX2 #7: F_ext = 59.3% (Table 2). Ours: 52.4% (N = 150), 41.1%
/// (N = 1000): NOT reproduced at paper scale (ratio 0.69, 18 pp low); the
/// reduced run lands inside ±10 pp by Poisson luck.
#[test]
fn px2_7_extreme_fraction() {
    let s = &reduced()[2];
    within(s.f_ext, 0.30, 0.65, "F_ext", &PX2_7);
}

/// PX2 #7: F_Si30 = 74.7% (Table 2). Ours: 73.3% (N = 150), 80.7%
/// (N = 1000). Reproduced (±10 pp at paper scale), and above the 50%
/// Hu et al. (2025) benchmark as in the paper.
#[test]
fn px2_7_low_inclination_sednoids() {
    let s = &reduced()[2];
    within(
        s.f_s_i30,
        PX2_7.f_s_i30.unwrap() - 0.15,
        1.0,
        "F_Si30",
        &PX2_7,
    );
    assert!(s.f_s_i30 > F_S_I30_INTRINSIC_MIN);
}

/// PX2 #7: A_i25 = 433.0 au (Table 2). Ours: 365 au (N = 150), 370 au
/// (N = 1000). Reproduced (ratio 0.85; our disk stops at a = 600 au, the
/// paper's reaches ~1200-1400 au).
#[test]
fn px2_7_low_inclination_detached_median_a() {
    let s = &reduced()[2];
    let published = PX2_7.a_i25.unwrap();
    within(s.a_i25 / published, 0.75, 1.0, "A_i25 / published", &PX2_7);
}

/// PX2 #7: F_hi = 7.2% (Table 2). Ours: 4.8% (N = 150), 3.9% (N = 1000).
/// Ours is a factor 0.54 of the published value at paper scale. It passes
/// only because the ±10 pp absolute band is loose for a small fraction;
/// as a ratio this is a miss.
#[test]
fn px2_7_high_inclination_fraction() {
    let s = &reduced()[2];
    within(s.f_hi, 0.0, PX2_7.f_hi + 0.10, "F_hi", &PX2_7);
}

// ---------------------------------------------------------------- PX2 #8

/// PX2 #8 (i = 30°): F_hi = 38.5% and F_Si30 = 20.7% (Table 2). Ours:
/// F_hi 36.2% / 31.9% and F_Si30 20.0% / 9.5% (N = 150 / 1000). F_hi
/// reproduced (±10 pp); F_Si30 is 11 pp low at paper scale (just outside),
/// but like the paper it falls below the 50% benchmark, which is the
/// paper's argument against i = 30° (Section 3.2.4).
#[test]
fn px2_8_inclined_planet_excites_inclinations() {
    let s = &reduced()[3];
    within(s.f_hi, PX2_8.f_hi - 0.10, PX2_8.f_hi + 0.10, "F_hi", &PX2_8);
    within(
        s.f_s_i30,
        0.0,
        PX2_8.f_s_i30.unwrap() + 0.10,
        "F_Si30",
        &PX2_8,
    );
    assert!(s.f_s_i30 < F_S_I30_INTRINSIC_MIN);
    // Ordering against the i = 1° planet (PX2 #7), as in Table 2.
    assert!(s.f_hi > 3.0 * reduced()[2].f_hi);
}

// ---------------------------------------------------------------- PX2 #5

/// PX2 #5 (1 M⊕): F_ext = 33.3% and r_sca/det = 0.78 (Table 2). Ours:
/// F_ext 36.3% / 36.3%, reproduced; r_sca/det 1.02 / 1.11 (N = 150 / 1000),
/// NOT reproduced (ratio 1.4).
#[test]
fn px2_5_one_earth_mass() {
    let s = &reduced()[1];
    within(
        s.f_ext,
        PX2_5.f_ext - 0.10,
        PX2_5.f_ext + 0.10,
        "F_ext",
        &PX2_5,
    );
    within(s.r_sca_det, 0.7, 1.5, "r_sca/det", &PX2_5);
}

/// PX2 #8: r_sca/det = 0.27 (Table 2). Ours: 1.04 (N = 150), 1.27
/// (N = 1000): NOT reproduced (ratio 4.7 at paper scale; same cause as
/// PX2 #7, no Neptune erosion of the scattered population).
#[test]
fn px2_8_scattered_to_detached_ratio() {
    let s = &reduced()[3];
    within(s.r_sca_det, 0.6, 1.8, "r_sca/det", &PX2_8);
}

/// PX2 #8: F_ext = 64.4% (Table 2). Ours: 46.8% (N = 150), 41.2%
/// (N = 1000): NOT reproduced (ratio 0.64 at paper scale, 23 pp low).
#[test]
fn px2_8_extreme_fraction() {
    let s = &reduced()[3];
    within(s.f_ext, 0.30, 0.58, "F_ext", &PX2_8);
}

/// PX2 #8: A_i25 = 309.5 au (Table 2). Ours: 402 au (N = 150), 405 au
/// (N = 1000): ratio 1.31 at paper scale, just inside the 0.75-1.33 band
/// (reproduced, marginally).
#[test]
fn px2_8_low_inclination_detached_median_a() {
    let s = &reduced()[3];
    let published = PX2_8.a_i25.unwrap();
    within(s.a_i25 / published, 1.1, 1.5, "A_i25 / published", &PX2_8);
}

/// PX2 #5: F_hi = 2.3% (Table 2). Ours: 0.0% (N = 150), 1.3% (N = 1000).
/// Inside ±10 pp, but a factor 0.57 at paper scale (0 at the reduced
/// scale), so as a ratio this is a miss.
#[test]
fn px2_5_high_inclination_fraction() {
    let s = &reduced()[1];
    within(s.f_hi, 0.0, 0.05, "F_hi", &PX2_5);
}

/// PX2 #5: F_Si30 = 88.4% (Table 2). Ours: 100.0% (N = 150), 93.7%
/// (N = 1000). Reproduced (±10 pp at paper scale; ratio 1.06).
#[test]
fn px2_5_low_inclination_sednoids() {
    let s = &reduced()[1];
    within(s.f_s_i30, 0.8, 1.0, "F_Si30", &PX2_5);
}

/// PX2 #5: A_i25 = 357.2 au (Table 2). Ours: 380 au (N = 150), 392 au
/// (N = 1000). Reproduced (ratio 1.10 at paper scale).
#[test]
fn px2_5_low_inclination_detached_median_a() {
    let s = &reduced()[1];
    let published = PX2_5.a_i25.unwrap();
    within(s.a_i25 / published, 0.9, 1.25, "A_i25 / published", &PX2_5);
}

// ---------------------------------------------------------------- PX2 #11

/// PX2 #11: A_i25 = 447.1 au (Table 2). Ours: 380 au (N = 150), 384 au
/// (N = 1000): ratio 0.86 at paper scale, reproduced (our disk stops at
/// a = 600 au).
#[test]
fn px2_11_low_inclination_detached_median_a() {
    let s = &reduced()[4];
    let published = PX2_11.a_i25.unwrap();
    within(s.a_i25 / published, 0.7, 1.0, "A_i25 / published", &PX2_11);
}

/// PX2 #11 (a = 500 au): F_ext = 49.6%, r_sca/det = 0.48, F_Si30 = 56.8%
/// (Table 2). Ours (N = 150 / 1000): F_ext 43.3% / 31.4% (NOT at paper
/// scale, ratio 0.63), r_sca/det 1.23 / 1.77 (NOT, ratio 3.7), F_Si30
/// 76.0% / 79.8% (NOT, 23 pp high). The wider planet reaches fewer of our
/// a ≤ 600 au particles.
#[test]
fn px2_11_wide_planet() {
    let s = &reduced()[4];
    within(s.f_ext, 0.25, 0.55, "F_ext", &PX2_11);
    within(s.r_sca_det, 0.8, 2.2, "r_sca/det", &PX2_11);
    within(s.f_s_i30, 0.6, 0.95, "F_Si30", &PX2_11);
}

// ---------------------------------------------------------------- paper scale

/// 1000 particles per model (about 5 min on 20 cores). Bands bracket the
/// recorded N = 1000 values quoted in the tests above.
#[test]
#[ignore]
fn paper_scale_table2() {
    let [control, px5, px7, px8, px11] = full();
    within(control.f_ext, 0.0, 0.01, "F_ext", &CONTROL_GM);
    assert!(control.n_detached <= 3);

    within(px7.r_sca_det, 0.9, 1.4, "r_sca/det", &PX2_7);
    within(px7.f_ext, 0.36, 0.47, "F_ext", &PX2_7);
    within(px7.f_s_i30, 0.70, 0.90, "F_Si30", &PX2_7);
    within(px7.a_i25 / PX2_7.a_i25.unwrap(), 0.75, 1.0, "A_i25", &PX2_7);
    within(px7.f_hi, 0.02, 0.06, "F_hi", &PX2_7);

    within(px8.f_hi, 0.28, 0.40, "F_hi", &PX2_8);
    within(px8.f_s_i30, 0.0, 0.2, "F_Si30", &PX2_8);

    within(px5.f_ext, 0.30, 0.43, "F_ext", &PX2_5);
    within(px5.r_sca_det, 0.9, 1.35, "r_sca/det", &PX2_5);
    // Mass trend of Table 2: the 2 M⊕ planet makes more extreme objects.
    assert!(px7.f_ext > px5.f_ext);

    within(px11.f_ext, 0.25, 0.38, "F_ext", &PX2_11);
    within(px11.r_sca_det, 1.4, 2.2, "r_sca/det", &PX2_11);
    within(
        px11.a_i25 / PX2_11.a_i25.unwrap(),
        0.75,
        0.95,
        "A_i25",
        &PX2_11,
    );

    within(px8.r_sca_det, 1.0, 1.5, "r_sca/det", &PX2_8);
    within(px8.f_ext, 0.36, 0.47, "F_ext", &PX2_8);
    within(px8.a_i25 / PX2_8.a_i25.unwrap(), 1.2, 1.4, "A_i25", &PX2_8);
}
