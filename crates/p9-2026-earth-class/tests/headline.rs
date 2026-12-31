//! Headline numbers of Lykawka, Bernardinelli & Horner (2026),
//! arXiv:2611.39197, Table 2, against the direct N-body model of this crate
//! (`nbody`: Neptune and Planet X2 massive bodies with close encounters
//! integrated, Jupiter-Uranus orbit-averaged, a primordial scattered disk
//! of test particles, 4.5 Gyr).
//!
//! The Table 2 numbers need 4.5 Gyr and are asserted only in the ignored
//! `paper_scale_table2` test (56 particles per model; 9185 s at 6 threads
//! on a loaded machine, ~11 CPU-hours). Tolerances there are statistical: a fraction F measured on n
//! objects is "reproduced" when |ours - published| ≤ 2σ with
//! σ = √(F_pub (1 - F_pub) / n); r_sca/det when |ln(ours / published)| ≤
//! 2 √(1/N_sca + 1/N_det); A_i25 when the published median lies inside our
//! 95% order-statistic interval. A number outside its band is a miss: it is
//! asserted at what the model gives, with the ratio and the cause in the
//! comment.
//!
//! The default suite runs the same integrator for 100 Myr on 24 particles
//! (about a minute at 3 threads) and checks the mechanics the 4.5 Gyr
//! numbers rest on.

use p9_2026_earth_class::model::DistantStats;
use p9_2026_earth_class::nbody::{run_models, Giants, NbodyConfig, NbodyResult};
use p9_2026_earth_class::published::{Table2Row, F_S_I30_INTRINSIC_MIN, ROWS};
use p9_2026_earth_class::{paper_scale_configs, table2_configs};

// ---------------------------------------------------------------- reduced

/// Control and PX2 #7, 24 particles each, 100 Myr.
fn reduced() -> Vec<NbodyResult> {
    let cfgs = table2_configs(24, 1.0e8, Giants::NeptuneDirect);
    run_models(&[cfgs[0].clone(), cfgs[2].clone()])
}

/// |ln(a_final / a_initial)| of the survivors with initial q in `q_range`.
fn log_a_changes(r: &NbodyResult, q_range: std::ops::Range<f64>) -> Vec<f64> {
    r.initial
        .iter()
        .zip(&r.final_orbits)
        .filter(|(ini, _)| q_range.contains(&ini.1))
        .filter_map(|(ini, fin)| fin.map(|f| (f.0 / ini.0).ln().abs()))
        .collect()
}

/// Neptune scatters: over 100 Myr, survivors whose perihelion starts near
/// Neptune (q < 33 au) random-walk in semimajor axis, while those starting
/// at q > 36 au and a < 150 au keep a; particles are lost; every
/// Bulirsch-Stoer encounter step converges. The orbit-averaged model this
/// crate used before had fixed a by construction.
#[test]
fn reduced_neptune_scatters_low_perihelion_orbits() {
    let res = reduced();
    for r in &res {
        assert_eq!(r.bs_failures, 0);
        let lost = r.final_orbits.iter().filter(|f| f.is_none()).count();
        assert!(lost >= 3, "lost {lost} of 24");
    }
    let control = &res[0];
    // Particles starting at q < 33 au and a < 300 au (aphelion well inside
    // the 1000 au removal distance): removed (scattered out past 1000 au or
    // in to 20 au) or a changed by more than 5%.
    let near: Vec<bool> = control
        .initial
        .iter()
        .zip(&control.final_orbits)
        .filter(|(ini, _)| ini.1 < 33.0 && ini.0 < 300.0)
        .map(|(ini, fin)| fin.is_none_or(|f| (f.0 / ini.0).ln().abs() > 0.05))
        .collect();
    let scattered = near.iter().filter(|&&s| s).count();
    assert!(
        2 * scattered >= near.len(),
        "only {scattered} of {} q < 33 au particles were removed or changed a by > 5%",
        near.len()
    );
    let far: Vec<f64> = control
        .initial
        .iter()
        .zip(&control.final_orbits)
        .filter(|(ini, _)| ini.1 > 36.0 && ini.0 < 150.0)
        .filter_map(|(ini, fin)| fin.map(|f| (f.0 / ini.0).ln().abs()))
        .collect();
    assert!(!far.is_empty());
    assert!(far.iter().all(|&x| x < 0.05), "{far:?}");

    // The libration windows (ending at 55.6, 77.8 and 100 Myr here) find
    // the particle that starts at a = 55.3 au in Neptune's 5:2 resonance
    // (55.4 au), and no resonance for survivors that circulate.
    for (ini, (fin, res)) in control
        .initial
        .iter()
        .zip(control.final_orbits.iter().zip(&control.resonances))
    {
        if let Some(f) = fin {
            println!("a {:6.1} -> {:6.1} q {:5.1} res {res:?}", ini.0, f.0, f.1);
        }
    }
    let k = control
        .initial
        .iter()
        .position(|ini| (ini.0 - 55.3).abs() < 0.1)
        .unwrap();
    assert_eq!(control.resonances[k], Some((5, 2)));
}

/// The chunked, multi-model driver gives the same orbits as one model run
/// alone (each chunk carries its own copy of the deterministic planets).
#[test]
fn run_models_is_independent_of_batching() {
    let cfgs = table2_configs(10, 2.0e6, Giants::NeptuneDirect);
    let both = run_models(&[cfgs[0].clone(), cfgs[3].clone()]);
    let alone = run_models(&[cfgs[3].clone()]);
    assert_eq!(both[1].final_orbits, alone[0].final_orbits);
}

// ---------------------------------------------------------------- cross-check

/// Direct Jupiter-Saturn-Uranus (the paper's set-up, 0.59 yr step) against
/// the averaged ring used for the 4.5 Gyr runs (8 yr step), control model,
/// 48 particles, 20 Myr (6.5 minutes at 3 threads on a loaded machine; the
/// direct giants cost ~20 times more per particle-step). Individual
/// scattered orbits are chaotic, so the comparison is statistical: the
/// survivor counts and the RMS change of ln a must agree within the noise
/// of 48 particles. Recorded: 38 vs 37 survivors, RMS |ln(a_f/a_i)| 0.179
/// (direct) vs 0.166 (averaged), ratio 1.08.
#[test]
#[ignore]
fn cross_check_direct_giants() {
    let mk = |giants| NbodyConfig {
        giants,
        perturber: None,
        n_particles: 48,
        t_years: 2.0e7,
        seed: 7,
    };
    let res = run_models(&[mk(Giants::Direct), mk(Giants::NeptuneDirect)]);
    let rms = |r: &NbodyResult| {
        let x = log_a_changes(r, 0.0..100.0);
        (x.iter().map(|v| v * v).sum::<f64>() / x.len() as f64).sqrt()
    };
    let surv: Vec<usize> = res.iter().map(|r| r.survivors().len()).collect();
    let (rd, rn) = (rms(&res[0]), rms(&res[1]));
    println!("survivors direct {} averaged {}", surv[0], surv[1]);
    println!("rms |ln a_f/a_i| direct {rd:.3} averaged {rn:.3}");
    assert!((surv[0] as f64 - surv[1] as f64).abs() <= 8.0);
    assert!((0.5..2.0).contains(&(rd / rn)), "{rd} vs {rn}");
}

// ---------------------------------------------------------------- paper scale

/// Is `ours` within 2σ (binomial, at the published fraction) of
/// `published`?
fn fraction_reproduced(ours: f64, published: f64, n: usize) -> bool {
    (ours - published).abs() <= 2.0 * DistantStats::binomial_sigma(published, n)
}

fn ratio_reproduced(s: &DistantStats, published: f64) -> bool {
    (s.r_sca_det / published).ln().abs() <= 2.0 * s.ln_r_sigma()
}

fn median_reproduced(s: &DistantStats, published: f64) -> bool {
    (s.a_i25_ci.0..=s.a_i25_ci.1).contains(&published)
}

fn print_row(row: &Table2Row, s: &DistantStats) {
    println!(
        "{:<11} n {:3} res {:3} sca {:3} det {:3} r {:.2} (pub {:.2}) F_hi {:.3} (pub {:.3}) F_ext {:.3} (pub {:.3}) sed {} F_Si30 {:.3} (pub {:?}) A_i25 {:.0} [{:.0}, {:.0}] n {} (pub {:?})",
        row.label,
        s.n,
        s.n_resonant,
        s.n_scattered,
        s.n_detached,
        s.r_sca_det,
        row.r_sca_det,
        s.f_hi,
        row.f_hi,
        s.f_ext,
        row.f_ext,
        s.n_sednoids,
        s.f_s_i30,
        row.f_s_i30,
        s.a_i25,
        s.a_i25_ci.0,
        s.a_i25_ci.1,
        s.n_i25,
        row.a_i25,
    );
}

/// 56 particles per model, 4.5 Gyr (9185 s at 6 threads; the same orbits
/// as a 15,142 s run at 3 threads, the result being thread-independent).
#[test]
#[ignore]
fn paper_scale_table2() {
    let res = run_models(&paper_scale_configs());
    let stats: Vec<DistantStats> = res.iter().map(NbodyResult::stats).collect();
    for (row, s) in ROWS.iter().zip(&stats) {
        print_row(row, s);
    }
    for (row, r) in ROWS.iter().zip(&res) {
        for ((ini, fin), resn) in r.initial.iter().zip(&r.final_orbits).zip(&r.resonances) {
            if let Some(f) = fin {
                println!(
                    "ORBIT {} {:.1} {:.1} {:.1} -> {:.1} {:.1} {:.1} {:?} ",
                    row.label, ini.0, ini.1, ini.2, f.0, f.1, f.2, resn
                );
            }
        }
    }
    let [control, px5, px7, px8, px11] = [&stats[0], &stats[1], &stats[2], &stats[3], &stats[4]];
    let [c_row, r5, r7, r8, r11] = ROWS;

    // F_hi. Reproduced within 2σ for all five: control 0/10 (published
    // 3.0%), #5 0/16 (2.3%), #7 0/16 (7.2%), #8 4/19 = 21.1% (38.5%),
    // #11 0/17 (16.4%, at 1.8σ). With 10-19 objects per model the test is
    // weak: 0 of 16 is within 2σ of anything below ~20%. The ordering is
    // the paper's: only the i = 30° planet makes high-i objects (four, with
    // i = 61°, 84°, 85° and 118°).
    for (row, s) in ROWS.iter().zip(&stats) {
        assert!(
            fraction_reproduced(s.f_hi, row.f_hi, s.n),
            "{} F_hi",
            row.label
        );
    }
    assert!(px8.f_hi > 0.15 && px7.f_hi == 0.0 && px11.f_hi == 0.0);

    // F_ext. Control 0/10 (0.5%) and #5 4/16 = 25% (33.3%) reproduced.
    // NOT reproduced for the 2 M⊕ planets: #7 4/16 = 25% vs 59.3% (ratio
    // 0.42), #8 6/19 = 31.6% vs 64.4% (0.49), #11 2/17 = 11.8% vs 49.6%
    // (0.24). Planet X2 does lift perihelia to 100-430 au, but only for
    // particles that start beyond ~150 au; the domain is dominated by
    // stable a = 55-125 au, q = 31-38 au orbits from our assumed initial
    // disk (see lib.rs).
    assert!(fraction_reproduced(control.f_ext, c_row.f_ext, control.n));
    assert!(fraction_reproduced(px5.f_ext, r5.f_ext, px5.n));
    for (s, row, ours) in [
        (px7, &r7, 4.0 / 16.0),
        (px8, &r8, 6.0 / 19.0),
        (px11, &r11, 2.0 / 17.0),
    ] {
        assert!(
            !fraction_reproduced(s.f_ext, row.f_ext, s.n),
            "{}",
            row.label
        );
        assert!(
            (s.f_ext - ours).abs() < 1e-9,
            "{} F_ext {}",
            row.label,
            s.f_ext
        );
    }

    // F_Si30 on 3, 4, 6 and 2 Sednoids: #5 3/3 (88.4%), #7 2/4 (74.7%),
    // #8 2/6 = 33% (20.7%), #11 1/2 (56.8%), all within 2σ, which at these
    // counts means little. The paper's argument holds in sign: the i = 30°
    // planet (#8) is the one below the 50% Hu et al. benchmark.
    for (row, s) in [(&r5, px5), (&r7, px7), (&r8, px8), (&r11, px11)] {
        assert!(
            fraction_reproduced(s.f_s_i30, row.f_s_i30.unwrap(), s.n_sednoids),
            "{} F_Si30",
            row.label
        );
    }
    assert!(px8.f_s_i30 < F_S_I30_INTRINSIC_MIN);
    assert_eq!(
        [
            px5.n_sednoids,
            px7.n_sednoids,
            px8.n_sednoids,
            px11.n_sednoids
        ],
        [3, 4, 6, 2]
    );

    // Stable resonant objects (libration in the 5:2, 7:2, 5:1, 17:2, 23:7,
    // 23:3, 17:3 or 36:1 in all three windows): 5, 5, 4, 4, 3 of the 10, 16,
    // 16, 19, 17 objects. They leave the scattered/detached counts.
    assert_eq!(
        stats.iter().map(|s| s.n_resonant).collect::<Vec<_>>(),
        [5, 5, 4, 4, 3]
    );

    // r_sca/det.
    // Control: 5 scattered, 0 detached (published 3.7). The control makes
    // no detached object at all; the paper's control has them at q ~ 50 au
    // from migration-era resonance and vZLK dynamics, absent here. With 5
    // scattered objects, 3.7 predicts 1.4 detached and P(0) = 0.26, so this
    // is not a measured miss but no measurement either.
    assert_eq!((control.n_scattered, control.n_detached), (5, 0));
    // PX2 #5: 5/6 = 0.83 vs 0.78. Reproduced.
    assert!(ratio_reproduced(px5, r5.r_sca_det));
    // NOT reproduced for the 2 M⊕ planets: #7 8/4 = 2.0 vs 0.32 (ratio
    // 6.3, 3.0σ), #8 7/8 = 0.88 vs 0.27 (ratio 3.3, 2.3σ), #11 10/4 = 2.5
    // vs 0.48 (ratio 5.2, 2.8σ). Same cause as F_ext: the scattered class
    // is the stable a = 55-125 au, q = 31-38 au part of our initial disk,
    // which Planet X2 at q = 200 au does not reach, and the detached class
    // is the few survivors that started beyond ~150 au.
    for (s, row, (sca, det)) in [
        (px7, &r7, (8, 4)),
        (px8, &r8, (7, 8)),
        (px11, &r11, (10, 4)),
    ] {
        assert!(!ratio_reproduced(s, row.r_sca_det), "{}", row.label);
        assert_eq!((s.n_scattered, s.n_detached), (sca, det), "{}", row.label);
    }
    // The paper's direction holds: every Planet X2 model has a ratio far
    // below the control's (infinite) one.
    assert!(stats[1..].iter().all(|s| s.r_sca_det.is_finite()));

    // A_i25 (median a of detached objects with i < 25°).
    // Control: none (published 124.4 au), as for r_sca/det.
    assert_eq!(control.n_i25, 0);
    // #5: 482 au, 95% interval 239-746 au, n = 5 (357.2): reproduced.
    // #8: 323 au, 146-498 au, n = 4 (309.5): reproduced.
    assert!(median_reproduced(px5, r5.a_i25.unwrap()));
    assert!(median_reproduced(px8, r8.a_i25.unwrap()));
    // #7: 382 au from n = 2 (433.0, ratio 0.88); #11: 243 au from n = 3
    // (447.1, ratio 0.54). Too few objects for an interval: untested
    // beyond the recorded values. All four Planet X2 medians are beyond
    // 200 au, the paper's point that low-i detached objects sit at several
    // hundred au (Section 3.2.4, "≳ 250 au" benchmark in Table 2).
    assert_eq!((px7.n_i25, px11.n_i25), (2, 3));
    assert!((px7.a_i25 - 382.0).abs() < 1.0 && (px11.a_i25 - 243.0).abs() < 1.0);
    assert!(stats[1..].iter().all(|s| s.a_i25 > 200.0));

    for (row, (s, r)) in ROWS.iter().zip(stats.iter().zip(&res)) {
        // One unconverged Bulirsch-Stoer step in #7 and one in #11 (after
        // 8 halvings) out of ~10^10 particle-steps.
        assert!(
            r.bs_failures <= 1,
            "{} bs_failures {}",
            row.label,
            r.bs_failures
        );
        println!(
            "{:<11} r_sca/det {} F_hi {} F_ext {} F_Si30 {} A_i25 {}",
            row.label,
            ratio_reproduced(s, row.r_sca_det),
            fraction_reproduced(s.f_hi, row.f_hi, s.n),
            fraction_reproduced(s.f_ext, row.f_ext, s.n),
            row.f_s_i30
                .map(|f| fraction_reproduced(s.f_s_i30, f, s.n_sednoids))
                .unwrap_or(false),
            row.a_i25.map(|a| median_reproduced(s, a)).unwrap_or(false),
        );
    }
}
