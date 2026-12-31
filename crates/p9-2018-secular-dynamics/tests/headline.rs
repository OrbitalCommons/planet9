//! Li, Hadden, Payne & Holman (2018): headline numbers against the published
//! values. Each tolerance is stated where it is used. The paper-scale
//! 500-particle run is `#[ignore]`d; a 40-particle version runs by default.

use p9_2018_secular_dynamics::inclined::{
    giants_precession_rates, integrate, Elements, Frame, SecularModel, DAYS_PER_GYR,
};
use p9_2018_secular_dynamics::population::{
    draw_starts, librating_fraction, retrograde_count, run_population, Setup,
};
use p9_2018_secular_dynamics::published::{
    CIRCULATION_BELOW_AU, FIG17_A_GRID_AU, FIG17_CIRCLES, FIG17_RP_AT_950_E06, FIG17_RP_AT_950_E08,
    J2_RATE_DEG_PER_GYR, LIBRATION_BAND_AU, P9_NODE_PERIOD_GYR, P9_RATE_DEG_PER_GYR,
    POPULATION_SIZE, RETROGRADE_OF_500, TNO_NODE_PERIOD_MYR,
};
use p9_2018_secular_dynamics::secular_model::{
    critical_semimajor_axis_typed, fixed_point_birth_typed, fixed_point_pericentre, nominal_p9,
};
use rayon::prelude::*;
use std::f64::consts::PI;
use uom::si::length::astronomical_unit;

const DEG_PER_GYR: f64 = 180.0 / PI * DAYS_PER_GYR;

/// Seed of the population runs.
const SEED: u64 = 2018;

/// Fig. 17: the critical semi-major axis and the fixed-point pericentre for
/// all eight published circles. The paper scanned a on a 10 AU grid (see
/// `published::FIG17_CIRCLES`), so a circle at a means the transition lies in
/// (a − 10, a]; we allow the full grid step either side, plus our 0.5 AU
/// bisection. r_p: ±2 AU (reading ±0.5 AU, and r_p falls by up to 1.5 AU
/// across one grid cell near the circle).
#[test]
fn fig17_critical_semimajor_axes() {
    let rows: Vec<(f64, f64, f64, f64, f64, f64)> = FIG17_CIRCLES
        .par_iter()
        .map(|&(a9, e9, a_pub, rp_pub)| {
            let mut p9 = nominal_p9();
            p9.a = a9;
            p9.e = e9;
            let a = critical_semimajor_axis_typed(&p9, 100.0, 800.0)
                .expect("transition inside 100–800 AU")
                .get::<astronomical_unit>();
            let rp = fixed_point_pericentre(a + 0.5, &p9).expect("fixed point above a_crit");
            (a9, e9, a, a_pub, rp, rp_pub)
        })
        .collect();
    let mut in_cell = 0;
    for &(a9, e9, a, a_pub, rp, rp_pub) in &rows {
        println!("a9 {a9} e9 {e9}: a_crit {a:.1} (paper {a_pub}), r_p {rp:.1} (paper {rp_pub})");
        assert!(
            (a - a_pub).abs() <= FIG17_A_GRID_AU + 0.5,
            "a_crit {a:.1} vs {a_pub}"
        );
        assert!((rp - rp_pub).abs() <= 2.0, "r_p {rp:.1} vs {rp_pub}");
        if a > a_pub - FIG17_A_GRID_AU - 0.5 && a <= a_pub + 0.5 {
            in_cell += 1;
        }
    }
    // Six of eight land inside the paper's own grid cell; the other two sit
    // within 1.5 AU of its edge.
    assert!(in_cell >= 6, "{in_cell} of 8 inside the grid cell");
}

/// Fig. 17, right edge (a = 950 AU): the libration-centre pericentre for the
/// nominal and the most eccentric P9. ±1.5 AU (figure reading).
#[test]
fn fig17_far_end() {
    for (e9, rp_pub) in [(0.6, FIG17_RP_AT_950_E06), (0.8, FIG17_RP_AT_950_E08)] {
        let mut p9 = nominal_p9();
        p9.e = e9;
        let rp = fixed_point_pericentre(950.0, &p9).expect("fixed point at 950 AU");
        println!("e9 {e9}: r_p(950) {rp:.1} (paper {rp_pub})");
        assert!((rp - rp_pub).abs() < 1.5, "{rp:.1} vs {rp_pub}");
    }
}

/// The fixed point is born in a saddle-node well below the paper's circle;
/// the paper's criterion (the energy maximum overtaking the circular orbit)
/// is what sets Fig. 17.
#[test]
fn fixed_point_birth_precedes_libration_region() {
    let p9 = nominal_p9();
    let birth = fixed_point_birth_typed(&p9, 100.0, 300.0)
        .expect("birth inside 100–300 AU")
        .get::<astronomical_unit>();
    let crit = critical_semimajor_axis_typed(&p9, 100.0, 300.0)
        .expect("a_crit")
        .get::<astronomical_unit>();
    println!("birth {birth:.1} AU, libration region {crit:.1} AU");
    assert!(birth < crit - 10.0);
}

/// §2.2.1 and §2.1 rates. Eq. 4 at a = 200 AU, r_p = 40 AU: 4200°/Gyr (2%,
/// the paper's "roughly"). P9's nodal period from Eq. 5: 13 Gyr (5%).
/// P9's own coplanar rate: the paper's particle is not given; at a = 200 AU it
/// spans the published −360°/Gyr across the population's 30–50 AU pericentres,
/// and at r_p = 40 AU it is within 10%.
#[test]
fn section2_rates() {
    let (w, _) = giants_precession_rates(200.0, 0.8);
    let j2 = w * DEG_PER_GYR;
    println!("Eq. 4 at (200 AU, e 0.8): {j2:.0} deg/Gyr (paper {J2_RATE_DEG_PER_GYR})");
    assert!((j2 / J2_RATE_DEG_PER_GYR - 1.0).abs() < 0.02);

    let (_, o9) = giants_precession_rates(500.0, 0.6);
    let p9_node = 360.0 / (o9.abs() * DEG_PER_GYR);
    println!("P9 nodal period {p9_node:.2} Gyr (paper {P9_NODE_PERIOD_GYR})");
    assert!((p9_node / P9_NODE_PERIOD_GYR - 1.0).abs() < 0.05);

    let p9 = nominal_p9();
    let model = SecularModel::with_quadrature(200.0, &p9, false, 512, 1024, 5.0);
    let rate = |rp: f64| model.coplanar_varpi_rate(1.0 - rp / 200.0, PI) * DEG_PER_GYR;
    let (r30, r40, r50) = (rate(30.0), rate(40.0), rate(50.0));
    println!("P9-only rate at 200 AU: r_p 30 {r30:.0}, 40 {r40:.0}, 50 {r50:.0} deg/Gyr");
    assert!(r50 < P9_RATE_DEG_PER_GYR && P9_RATE_DEG_PER_GYR < r30);
    assert!((r40 / P9_RATE_DEG_PER_GYR - 1.0).abs() < 0.10);

    // Miss, kept honest: Eq. 5 for the Fig. 2 TNO (a = 368.75 AU, e = 0.867)
    // gives a 690 Myr nodal period, not the printed 276 Myr (Eq. 4's ω̇ gives
    // 345 Myr). No orbit stated in the paper reproduces 276 Myr.
    let (w_t, o_t) = giants_precession_rates(368.75, 0.867);
    let node_myr = 360.0 / (o_t.abs() * DEG_PER_GYR) * 1e3;
    let omega_myr = 360.0 / (w_t * DEG_PER_GYR) * 1e3;
    println!("Fig. 2 TNO: node {node_myr:.0} Myr, omega {omega_myr:.0} Myr (paper {TNO_NODE_PERIOD_MYR})");
    assert!((node_myr - 690.0).abs() < 5.0);
}

/// One trajectory's extremes over 4 Gyr.
struct Track {
    e_min: f64,
    e_max: f64,
    i_max_deg: f64,
    /// First time above 90° (Gyr).
    flip: Option<f64>,
    theta_min_deg: f64,
    theta_max_deg: f64,
}

/// Figs. 14–16 initial condition (i₀ = 5°, ω = π, Ω = 0), run for 4 Gyr.
fn trajectory(a: f64, e0: f64, with_j2: bool, frame: Frame) -> Track {
    let mut model = SecularModel::new(a, &nominal_p9(), with_j2);
    model.frame = frame;
    let el = Elements {
        e: e0,
        i: 5f64.to_radians(),
        omega: PI,
        node: 0.0,
    };
    let mut t = Track {
        e_min: 1.0,
        e_max: 0.0,
        i_max_deg: 0.0,
        flip: None,
        theta_min_deg: 360.0,
        theta_max_deg: 0.0,
    };
    integrate(&model, &el, 4.0, 1e-8, 5.0, |s| {
        t.e_min = t.e_min.min(s.el.e);
        t.e_max = t.e_max.max(s.el.e);
        t.i_max_deg = t.i_max_deg.max(s.el.i.to_degrees());
        t.theta_min_deg = t.theta_min_deg.min(s.theta_e.to_degrees());
        t.theta_max_deg = t.theta_max_deg.max(s.theta_e.to_degrees());
        if t.flip.is_none() && s.el.i > PI / 2.0 {
            t.flip = Some(s.t_gyr);
        }
        true
    });
    t
}

/// Figs. 14–16, qualitative: region 1 (a = 100 AU, e₀ = 0.65) — with J2 e
/// stays in 0.65–0.66 and i at 5°, without J2 the orbit flips within the
/// first Gyr; region 2 (350 AU, 0.85) — with J2 no flip, e in 0.77–0.85, θₑ
/// librating within 180 ± 30°, without J2 a flip within the first Gyr; region
/// 3 (350 AU, 0.6) — with J2 the orbit flips (paper: near 0.8 Gyr) in the
/// paper's Eq. 7 convention, but not in the apsidal frame.
#[test]
fn figs14_to_16_trajectories() {
    let t = trajectory(100.0, 0.65, true, Frame::Paper);
    assert!(t.e_min > 0.645 && t.e_max < 0.665 && t.i_max_deg < 5.5 && t.flip.is_none());
    let t = trajectory(100.0, 0.65, false, Frame::Paper);
    assert!(
        t.flip.is_some_and(|f| f < 1.0),
        "Fig. 14 no-J2 flip {:?}",
        t.flip
    );

    let t = trajectory(350.0, 0.85, true, Frame::Paper);
    println!(
        "Fig. 15 with J2: e {:.3}-{:.3}, i_max {:.1}, theta {:.0}-{:.0}",
        t.e_min, t.e_max, t.i_max_deg, t.theta_min_deg, t.theta_max_deg
    );
    assert!(t.flip.is_none() && t.i_max_deg < 10.0);
    assert!(t.e_min > 0.74 && t.e_max < 0.86);
    assert!(t.theta_min_deg > 150.0 && t.theta_max_deg < 210.0);
    let t = trajectory(350.0, 0.85, false, Frame::Paper);
    assert!(
        t.flip.is_some_and(|f| f < 1.0),
        "Fig. 15 no-J2 flip {:?}",
        t.flip
    );

    let t = trajectory(350.0, 0.6, true, Frame::Paper);
    println!("Fig. 16 with J2, Eq. 7 frame: first flip {:?} Gyr", t.flip);
    assert!(t.flip.is_some_and(|f| f < 1.5));
    let t = trajectory(350.0, 0.6, true, Frame::Apsidal);
    println!("Fig. 16 with J2, apsidal frame: i_max {:.1}", t.i_max_deg);
    assert!(t.flip.is_none());
}

/// Reduced §2.2.1 population (40 of the paper's 500): structure only. No
/// particle below 250 AU flips (paper: "where a < 250 AU, the inclination of
/// the TNOs stay low for the entire 4 Gyr"), and some above 300 AU do.
#[test]
fn reduced_population_structure() {
    let p9 = nominal_p9();
    let out = run_population(&p9, &draw_starts(40, SEED), 4.0, &Setup::default());
    let low_flips = out
        .iter()
        .filter(|o| o.start.a < 250.0 && o.retrograde)
        .count();
    let high_flips = out
        .iter()
        .filter(|o| o.start.a > 300.0 && o.retrograde)
        .count();
    println!(
        "40 particles: {} retrograde ({low_flips} below 250 AU)",
        retrograde_count(&out)
    );
    assert_eq!(low_flips, 0);
    assert!(high_flips >= 1);
}

/// Paper scale: 500 particles for 4 Gyr (about 5 minutes at 4 threads).
///
/// Retrograde count: the paper's 105 of 500 against our 77 (seed 2018). The
/// count moves by ±2–4 per 100 particles with quadrature (192×384 nodes) or
/// softening (0.005 a₉), and seeds 7 and 99 give 79 and 89 (binomial
/// σ ≈ 8), so the gap to 105 (2–3σ for every seed) is a documented miss, not
/// noise. Asserted: our count in 60–95, below
/// the published value.
///
/// Apsidal libration against the §2.2.1 band ("∆ϖ circulates when ... a ≲
/// 200 AU"; "when a increases to ∼ 210 − 300 AU, ∆ϖ stops circulating and
/// starts to librate around 180°"): fewer than 30% librate below 200 AU, more
/// than 80% librate across 210–300 AU, and the onset (the first 20 AU window,
/// stepped by 5 AU, where most particles librate) lies within 20 AU of the
/// 200–210 AU edge the text gives (the paper's "≲" and "∼").
#[test]
#[ignore]
fn paper_scale_population() {
    let p9 = nominal_p9();
    let out = run_population(
        &p9,
        &draw_starts(POPULATION_SIZE, SEED),
        4.0,
        &Setup::default(),
    );
    let n_retro = retrograde_count(&out);
    let (l1, n1) = librating_fraction(&out, 150.0, CIRCULATION_BELOW_AU);
    let (l2, n2) = librating_fraction(&out, 200.0, 250.0);
    println!("retrograde {n_retro}/{POPULATION_SIZE} (paper {RETROGRADE_OF_500})");
    println!("librating: 150-200 AU {l1}/{n1}, 200-250 AU {l2}/{n2}");
    for k in 0..8 {
        let lo = 150.0 + 50.0 * k as f64;
        let (l, n) = librating_fraction(&out, lo, lo + 50.0);
        let r = out
            .iter()
            .filter(|o| (lo..lo + 50.0).contains(&o.start.a) && o.retrograde)
            .count();
        println!("  a {lo}-{}: librate {l}/{n}, retrograde {r}", lo + 50.0);
    }
    assert!((60..=95).contains(&n_retro));
    assert!(n_retro < RETROGRADE_OF_500);
    let (band_lo, band_hi) = LIBRATION_BAND_AU;
    let (lb, nb) = librating_fraction(&out, band_lo, band_hi);
    let onset = (0..80)
        .map(|k| 150.0 + 5.0 * k as f64)
        .find(|&lo| {
            let (l, n) = librating_fraction(&out, lo, lo + 20.0);
            n > 0 && 2 * l > n
        })
        .map(|lo| lo + 10.0)
        .expect("libration onset");
    println!("librating {band_lo}-{band_hi} AU: {lb}/{nb}; onset {onset} AU");
    assert!((l1 as f64) < 0.3 * n1 as f64);
    assert!((lb as f64) > 0.8 * nb as f64);
    assert!((CIRCULATION_BELOW_AU - 20.0..=band_lo + 20.0).contains(&onset));

    let apsidal = run_population(
        &p9,
        &draw_starts(POPULATION_SIZE, SEED),
        4.0,
        &Setup {
            frame: Frame::Apsidal,
            ..Setup::default()
        },
    );
    println!(
        "apsidal frame: retrograde {}/{POPULATION_SIZE}",
        retrograde_count(&apsidal)
    );
}
