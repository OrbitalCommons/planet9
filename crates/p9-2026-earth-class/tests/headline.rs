//! Headline numbers of Lykawka, Bernardinelli & Horner (2026),
//! arXiv:2611.39197, Table 2, against the direct N-body model of this crate
//! (`nbody`: Neptune and Planet X2 massive bodies with close encounters
//! integrated, Jupiter-Uranus orbit-averaged, a primordial scattered disk
//! of test particles, 4.5 Gyr).
//!
//! The Table 2 numbers need 4.5 Gyr and are asserted only in the ignored
//! `paper_scale_table2` test (56 particles per model; 7903 s at 6 threads
//! on a loaded machine, ~11 CPU-hours). Tolerances there are statistical:
//! a fraction F measured on n
//! objects is "reproduced" when |ours - published| ≤ 2σ with
//! σ = √(F_pub (1 - F_pub) / n); r_sca/det when |ln(ours / published)| ≤
//! 2 √(1/N_sca + 1/N_det); A_i25 when the published median lies inside our
//! 95% order-statistic interval. A number outside its band is a miss: it is
//! asserted at what the model gives, with the ratio and the cause in the
//! comment.
//!
//! The default suite runs the same integrator and disk (the first 16
//! particles per model) for 100 Myr, about 85 s at 6 threads, with one test
//! per Table 2 number. Each prints the published value and our ratio and
//! asserts the reduced-run value within its own counting noise; 100 Myr is
//! 2% of the paper's integration, so these are regression checks of the
//! model, not reproductions. A mechanics test checks the scattering and
//! resonance behaviour the 4.5 Gyr numbers rest on.

use std::sync::OnceLock;

use p9_2026_earth_class::model::DistantStats;
use p9_2026_earth_class::nbody::{run_models, Fate, Giants, NbodyConfig, NbodyResult};
use p9_2026_earth_class::published::{
    Table2Row, CONTROL_GM, F_S_I30_INTRINSIC_MIN, PX2_11, PX2_5, PX2_7, PX2_8, ROWS,
};
use p9_2026_earth_class::{paper_scale_configs, table2_configs};

// ---------------------------------------------------------------- reduced

/// Particles per model and length of the reduced run.
const N_REDUCED: usize = 16;
const T_REDUCED_YEARS: f64 = 1.0e8;

/// All five Table 2 models, [`N_REDUCED`] particles each (the first 16 of
/// the paper-scale disk), [`T_REDUCED_YEARS`], computed once and shared.
fn reduced() -> &'static [NbodyResult] {
    static CELL: OnceLock<Vec<NbodyResult>> = OnceLock::new();
    CELL.get_or_init(|| {
        run_models(&table2_configs(
            N_REDUCED,
            T_REDUCED_YEARS,
            Giants::NeptuneDirect,
        ))
    })
}

fn reduced_stats(k: usize) -> DistantStats {
    reduced()[k].stats()
}

/// Reduced-scale check of a fraction measured on `n` objects: our value
/// must stay within its own counting noise (2σ binomial, with a floor of
/// one object) of the value recorded from this run. `published` and the
/// ratio are printed; at 100 Myr (2% of the paper's 4.5 Gyr) the model is
/// not expected to match them, and the 4.5 Gyr comparison is
/// `paper_scale_table2`.
fn reduced_fraction(what: &str, ours: f64, n: usize, recorded: f64, published: f64) {
    let sigma = (recorded * (1.0 - recorded)).max(1.0 / n as f64).sqrt() / (n as f64).sqrt();
    println!(
        "{what}: ours {ours:.3} (n = {n}), published {published:.3}, ratio {:.2}",
        ours / published
    );
    assert!(
        (ours - recorded).abs() <= 2.0 * sigma,
        "{what}: {ours} vs recorded {recorded}"
    );
}

/// Reduced-scale check of r_sca/det: the scattered and detached counts
/// recorded from this run, within Poisson noise.
fn reduced_ratio(what: &str, s: &DistantStats, rec: (usize, usize), published: f64) {
    println!(
        "{what}: ours {}/{} = {:.2}, published {published}, ratio {:.2}",
        s.n_scattered,
        s.n_detached,
        s.r_sca_det,
        s.r_sca_det / published
    );
    for (got, want) in [(s.n_scattered, rec.0), (s.n_detached, rec.1)] {
        let tol = 2.0 * (want.max(1) as f64).sqrt();
        assert!(
            (got as f64 - want as f64).abs() <= tol,
            "{what}: {got} vs {want}"
        );
    }
}

/// Reduced-scale check of A_i25 on `rec_n` objects: the median recorded
/// from this run, within ±25% (the spread of a median of 1-3 values drawn
/// from a 150-800 au range), or no low-i detached object if `rec_n` = 0.
fn reduced_median(what: &str, s: &DistantStats, rec_n: usize, rec: f64, published: f64) {
    println!(
        "{what}: ours {:.0} au (n = {}), published {published} au, ratio {:.2}",
        s.a_i25,
        s.n_i25,
        s.a_i25 / published
    );
    if rec_n == 0 {
        assert_eq!(s.n_i25, 0, "{what}");
    } else {
        assert!(s.n_i25 >= 1, "{what}");
        assert!((s.a_i25 / rec - 1.0).abs() <= 0.25, "{what}: {}", s.a_i25);
    }
}

/// Reduced-scale check of F_Si30 on `rec_n` Sednoids recorded from this
/// run (none is the expected state for most models at 100 Myr: Planet X2
/// needs > 1 Gyr to lift perihelia above 60 au, Section 3.2.1).
fn reduced_sednoids(what: &str, s: &DistantStats, rec_n: usize, rec: f64, published: f64) {
    println!(
        "{what}: ours {:.2} on {} Sednoids, published {published}, ratio {:.2}",
        s.f_s_i30,
        s.n_sednoids,
        s.f_s_i30 / published
    );
    assert!(s.n_sednoids <= rec_n + 2, "{what}: {}", s.n_sednoids);
    if rec_n > 0 && s.n_sednoids > 0 {
        reduced_fraction(what, s.f_s_i30, s.n_sednoids, rec, published);
    }
}

// Control-GM (published: r_sca/det 3.7, F_hi 3.0%, F_ext 0.5%, A_i25
// 124.4 au; Table 2). At 4.5 Gyr: 5 scattered / 0 detached, 0/10, 0/10, no
// low-i detached object.

/// Control r_sca/det, published 3.7: ours 4/0 (no detached object; ratio
/// undefined), as at 4.5 Gyr.
#[test]
fn control_r_sca_det() {
    reduced_ratio(
        "Control r_sca/det",
        &reduced_stats(0),
        (4, 0),
        CONTROL_GM.r_sca_det,
    );
}

/// Control F_hi, published 3.0%: ours 0/9 (ratio 0).
#[test]
fn control_f_hi() {
    let s = reduced_stats(0);
    reduced_fraction("Control F_hi", s.f_hi, s.n, 0.0, CONTROL_GM.f_hi);
}

/// Control F_ext, published 0.5%: ours 0/9 (ratio 0; within 2σ at n = 9).
#[test]
fn control_f_ext() {
    let s = reduced_stats(0);
    reduced_fraction("Control F_ext", s.f_ext, s.n, 0.0, CONTROL_GM.f_ext);
}

/// Control A_i25, published 124.4 au: none (no detached object).
#[test]
fn control_a_i25() {
    let s = reduced_stats(0);
    reduced_median("Control A_i25", &s, 0, f64::NAN, CONTROL_GM.a_i25.unwrap());
}

// PX2 #5, 1 M⊕ at 350/200 au, i = 1° (published: 0.78, 2.3%, 33.3%,
// 88.4%, 357.2 au). At 100 Myr this planet has not yet detached anything.

/// #5 r_sca/det, published 0.78: ours 9/0 (ratio undefined; 0.83 at
/// 4.5 Gyr).
#[test]
fn px2_5_r_sca_det() {
    reduced_ratio("#5 r_sca/det", &reduced_stats(1), (9, 0), PX2_5.r_sca_det);
}

/// #5 F_hi, published 2.3%: ours 0/11.
#[test]
fn px2_5_f_hi() {
    let s = reduced_stats(1);
    reduced_fraction("#5 F_hi", s.f_hi, s.n, 0.0, PX2_5.f_hi);
}

/// #5 F_ext, published 33.3%: ours 0/11 (ratio 0; 25% at 4.5 Gyr).
#[test]
fn px2_5_f_ext() {
    let s = reduced_stats(1);
    reduced_fraction("#5 F_ext", s.f_ext, s.n, 0.0, PX2_5.f_ext);
}

/// #5 F_Si30, published 88.4%: no Sednoid yet (3/3 at 4.5 Gyr).
#[test]
fn px2_5_f_s_i30() {
    let s = reduced_stats(1);
    reduced_sednoids("#5 F_Si30", &s, 0, f64::NAN, PX2_5.f_s_i30.unwrap());
}

/// #5 A_i25, published 357.2 au: no low-i detached object yet (482 au at
/// 4.5 Gyr).
#[test]
fn px2_5_a_i25() {
    let s = reduced_stats(1);
    reduced_median("#5 A_i25", &s, 0, f64::NAN, PX2_5.a_i25.unwrap());
}

// PX2 #7, 2 M⊕ at 350/200 au, i = 1° (published: 0.32, 7.2%, 59.3%,
// 74.7%, 433.0 au).

/// #7 r_sca/det, published 0.32: ours 8/4 = 2.0 (ratio 6.3; 2.0 at
/// 4.5 Gyr as well).
#[test]
fn px2_7_r_sca_det() {
    reduced_ratio("#7 r_sca/det", &reduced_stats(2), (8, 4), PX2_7.r_sca_det);
}

/// #7 F_hi, published 7.2%: ours 0/13.
#[test]
fn px2_7_f_hi() {
    let s = reduced_stats(2);
    reduced_fraction("#7 F_hi", s.f_hi, s.n, 0.0, PX2_7.f_hi);
}

/// #7 F_ext, published 59.3%: ours 0/13 (ratio 0; 25% at 4.5 Gyr).
#[test]
fn px2_7_f_ext() {
    let s = reduced_stats(2);
    reduced_fraction("#7 F_ext", s.f_ext, s.n, 0.0, PX2_7.f_ext);
}

/// #7 F_Si30, published 74.7%: no Sednoid yet (2/4 at 4.5 Gyr).
#[test]
fn px2_7_f_s_i30() {
    let s = reduced_stats(2);
    reduced_sednoids("#7 F_Si30", &s, 0, f64::NAN, PX2_7.f_s_i30.unwrap());
}

/// #7 A_i25, published 433.0 au: ours 290 au on 3 objects (ratio 0.67).
#[test]
fn px2_7_a_i25() {
    let s = reduced_stats(2);
    reduced_median("#7 A_i25", &s, 3, 290.0, PX2_7.a_i25.unwrap());
}

// PX2 #8, 2 M⊕ at 350/200 au, i = 30° (published: 0.27, 38.5%, 64.4%,
// 20.7%, 309.5 au).

/// #8 r_sca/det, published 0.27: ours 7/3 = 2.33 (ratio 8.6; 0.88 at
/// 4.5 Gyr).
#[test]
fn px2_8_r_sca_det() {
    reduced_ratio("#8 r_sca/det", &reduced_stats(3), (7, 3), PX2_8.r_sca_det);
}

/// #8 F_hi, published 38.5%: ours 0/12 (the high-i orbits of the 4.5 Gyr
/// run, 4/19, take longer to form).
#[test]
fn px2_8_f_hi() {
    let s = reduced_stats(3);
    reduced_fraction("#8 F_hi", s.f_hi, s.n, 0.0, PX2_8.f_hi);
}

/// #8 F_ext, published 64.4%: ours 1/12 = 8.3% (ratio 0.13).
#[test]
fn px2_8_f_ext() {
    let s = reduced_stats(3);
    reduced_fraction("#8 F_ext", s.f_ext, s.n, 1.0 / 12.0, PX2_8.f_ext);
}

/// #8 F_Si30, published 20.7%: ours 1/1 (ratio 4.8, one object).
#[test]
fn px2_8_f_s_i30() {
    let s = reduced_stats(3);
    reduced_sednoids("#8 F_Si30", &s, 1, 1.0, PX2_8.f_s_i30.unwrap());
}

/// #8 A_i25, published 309.5 au: ours 261 au on 1 object (ratio 0.84).
#[test]
fn px2_8_a_i25() {
    let s = reduced_stats(3);
    reduced_median("#8 A_i25", &s, 1, 261.0, PX2_8.a_i25.unwrap());
}

// PX2 #11, 2 M⊕ at 500/200 au, i = 1° (published: 0.48, 16.4%, 49.6%,
// 56.8%, 447.1 au).

/// #11 r_sca/det, published 0.48: ours 5/3 = 1.67 (ratio 3.5).
#[test]
fn px2_11_r_sca_det() {
    reduced_ratio("#11 r_sca/det", &reduced_stats(4), (5, 3), PX2_11.r_sca_det);
}

/// #11 F_hi, published 16.4%: ours 0/10.
#[test]
fn px2_11_f_hi() {
    let s = reduced_stats(4);
    reduced_fraction("#11 F_hi", s.f_hi, s.n, 0.0, PX2_11.f_hi);
}

/// #11 F_ext, published 49.6%: ours 2/10 = 20% (ratio 0.40).
#[test]
fn px2_11_f_ext() {
    let s = reduced_stats(4);
    reduced_fraction("#11 F_ext", s.f_ext, s.n, 0.2, PX2_11.f_ext);
}

/// #11 F_Si30, published 56.8%: no Sednoid yet (1/2 at 4.5 Gyr).
#[test]
fn px2_11_f_s_i30() {
    let s = reduced_stats(4);
    reduced_sednoids("#11 F_Si30", &s, 0, f64::NAN, PX2_11.f_s_i30.unwrap());
}

/// #11 A_i25, published 447.1 au: ours 410 au on 2 objects (ratio 0.92).
#[test]
fn px2_11_a_i25() {
    let s = reduced_stats(4);
    reduced_median("#11 A_i25", &s, 2, 410.0, PX2_11.a_i25.unwrap());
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

/// Neptune scatters: over 100 Myr, non-resonant particles whose perihelion
/// starts near Neptune (q < 33 au) are lost or random-walk in semimajor
/// axis, while those starting at q > 36 au and a < 150 au keep a; every
/// encounter is resolved (no unresolved retirements). The orbit-averaged
/// model this crate used before had fixed a by construction.
#[test]
fn reduced_neptune_scatters_low_perihelion_orbits() {
    let res = reduced();
    for r in res {
        assert_eq!(r.n_unresolved(), 0);
        assert!(r.n_removed() >= 3, "removed {}", r.n_removed());
    }
    let control = &res[0];
    // Particles starting at q < 33 au and a < 300 au (aphelion well inside
    // the 1000 au removal distance), pooled over the five models, leaving
    // out survivors that the resonance check finds librating (resonances
    // protect them from Neptune): removed (scattered out past the removal
    // distance or in to 20 au) or a changed by more than 5%.
    let near: Vec<bool> = res
        .iter()
        .flat_map(|r| {
            r.initial
                .iter()
                .zip(r.final_orbits.iter().zip(&r.resonances))
        })
        .filter(|(ini, (_, resn))| ini.1 < 33.0 && ini.0 < 300.0 && resn.is_none())
        .map(|(ini, (fin, _))| fin.is_none_or(|f| (f.0 / ini.0).ln().abs() > 0.05))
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

    // The libration windows (ending at 83, 117 and 150 Myr here) find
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
    println!(
        "unresolved direct {} averaged {}",
        res[0].n_unresolved(),
        res[1].n_unresolved()
    );
    assert_eq!((res[0].n_unresolved(), res[1].n_unresolved()), (0, 0));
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

/// 56 particles per model, 4.5 Gyr (7903 s at 6 threads). On the p9-core
/// with unresolved-encounter retirement (#423, #426; 20 BS halvings) every
/// surviving orbit is bit-identical to the earlier runs (3 and 6 threads,
/// 8 halvings): the two encounters that used to end unconverged (one in #7,
/// one in #11) now converge, and both particles were removed anyway.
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
        // Unresolved encounters (p9-core HybridStepReport), counted apart
        // from physical removals and left out of the final population.
        // Recorded: 0 in every model; survived / removed 10/46, 16/40,
        // 16/40, 19/37, 17/39.
        println!(
            "{:<11} survived {} removed {} unresolved {}",
            row.label,
            r.survivors().len(),
            r.n_removed(),
            r.n_unresolved()
        );
        for f in &r.fates {
            if let Fate::Unresolved {
                t_years,
                last_orbit,
            } = f
            {
                println!(
                    "UNRESOLVED {} at {:.3} Gyr, last a {:.1} q {:.1} i {:.1}",
                    row.label,
                    t_years / 1e9,
                    last_orbit.0,
                    last_orbit.1,
                    last_orbit.2
                );
            }
        }
        assert!(r.n_unresolved() <= 1, "{}", row.label);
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
