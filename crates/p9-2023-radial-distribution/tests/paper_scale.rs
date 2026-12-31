//! The long runs: the three models from t = 0 through the 10 Myr cluster
//! stage, and the larger encounter-distance scan. Run with
//! `cargo test --release -p p9-2023-radial-distribution -- --ignored`.
//!
//! `P9_NESVORNY_DUMP_DIR=<dir>` makes `cluster_stage_models` write its end
//! states and the stored checkpoint (`data/cluster1_checkpoint_5p15myr.csv`)
//! to `<dir>`; `P9_NESVORNY_LOAD_DIR=<dir>` makes it read end states written
//! that way instead of integrating, to re-check the assertions in seconds.

use p9_2023_radial_distribution::census::{census, detached_sdos, select, Census, TARGETS_AU};
use p9_2023_radial_distribution::des::{des_detached_a, ks_test, weighted_a};
use p9_2023_radial_distribution::experiment::{
    checkpoint_file_text, cluster1_history, geometry_ensemble, run_models, stored_checkpoint,
    window_ensemble, FULL_RUN_DISK_SEED, FULL_RUN_N_DISK, FULL_RUN_STAR_SEED,
};
use p9_2023_radial_distribution::migration::NEPTUNE;
use p9_2023_radial_distribution::nbody::{
    checkpoint_from_str, checkpoint_to_string, planet_a, Settings, System,
};
use std::env::var;
use std::fs::{read_to_string, write};
use std::time::Instant;

const MODELS: [&str; 3] = ["galaxy", "cluster1", "cluster2"];

/// End states of Galaxy, Cluster1 and Cluster2, integrated or reloaded.
fn end_states() -> [System; 3] {
    if let Ok(dir) = var("P9_NESVORNY_LOAD_DIR") {
        return MODELS.map(|name| {
            checkpoint_from_str(&read_to_string(format!("{dir}/{name}.csv")).expect("dump"))
        });
    }
    let dump_dir = var("P9_NESVORNY_DUMP_DIR").ok();
    let started = Instant::now();
    let out = run_models(
        FULL_RUN_N_DISK,
        FULL_RUN_DISK_SEED,
        FULL_RUN_STAR_SEED,
        &Settings::default(),
        true,
        &mut |checkpoint| {
            if let Some(dir) = &dump_dir {
                write(
                    format!("{dir}/cluster1_checkpoint_5p15myr.csv"),
                    checkpoint_file_text(checkpoint),
                )
                .expect("write checkpoint");
            }
        },
    );
    println!("run time {:.0} s", started.elapsed().as_secs_f64());
    let states = [out.galaxy, out.cluster1, out.cluster2];
    if let Some(dir) = &dump_dir {
        for (name, system) in MODELS.iter().zip(&states) {
            write(
                format!("{dir}/{name}.csv"),
                checkpoint_to_string(system, |_| true),
            )
            .expect("write dump");
        }
    }
    states
}

fn report(label: &str, system: &System, c: &Census) {
    println!(
        "== {label}: sources {:?}, surviving % {:.1?}, a_N = {:.2} au",
        c.n_source,
        c.surviving_pct,
        planet_a(system, NEPTUNE)
    );
    for (t, range) in TARGETS_AU.iter().enumerate() {
        println!(
            "  a {:>6}-{:<6} all q: {:5.2?} %   q > 35 au: {:5.2?} %",
            range.0, range.1, c.all_pct[t], c.decoupled_pct[t]
        );
    }
    for a_max in [200.0, 500.0] {
        let det = detached_sdos(system, a_max);
        let des = des_detached_a(a_max);
        let mut a: Vec<f64> = det.iter().map(|b| b.a).collect();
        a.sort_by(f64::total_cmp);
        println!(
            "  detached 60-{a_max}: a = {a:.0?}; K-S p intrinsic {:.4}, biased {:.4}",
            ks_test(&des, &weighted_a(&det, false)).p,
            ks_test(&des, &weighted_a(&det, true)).p,
        );
    }
    println!(
        "  Sedna-like (300 < a < 800 au, 60 < q < 100 au): {}",
        select(system, (300.0, 800.0), (60.0, 100.0)).len()
    );
}

/// Row of [`TARGETS_AU`] for the scattered disk and the Fernández cloud, and
/// column of the whole 4–30 au source.
const SCATTERED_DISK: usize = 0;
const FERNANDEZ: usize = 1;
const WHOLE: usize = 0;

/// Galaxy, Cluster1 and Cluster2 at the end of the cluster stage (10 Myr),
/// 1200 planetesimals each, against Table 1 and Sect. 3. Measured once:
/// 2823 s on 6 threads.
///
/// **Fernández cloud, 250–5000 au, % of the 4–30 au bodies** (Table 1:
/// Galaxy 0.39, Cluster1 7.4, Cluster2 6.9; by source zone 7.2/8.1/6.8 and
/// 6.8/7.6/6.3). Ours at 10 Myr, all perihelia: Galaxy 1.25 (bodies in
/// transit, none decoupled), Cluster1 3.83 (2.39/4.77/3.69), Cluster2 3.75
/// (1.99/5.64/2.87); with q > 35 au: 0, 3.08, 2.50. The cluster makes the
/// cloud and the two cluster runs agree with each other, as published, but
/// the fraction is 0.52 and 0.54 of the published one. NOT reproduced;
/// asserted as found (46 and 45 bodies, so ±0.6 percentage points). Not
/// published and bearing on it: the stellar mass table (Heisler et al. 1987
/// without white dwarfs; Kroupa 2001 over 0.01–50 M_sun is used here), the
/// encounter list of Fig. 3, the orientation of the Sun's cluster orbit, and
/// Uranus's migration; and 60% of the 20–30 au bodies are still in the disk
/// at 10 Myr in this run.
///
/// **Close-encounter implant, 50–250 au** (Table 1: scattered disk 0.34% in
/// Cluster2 against 0.19% in Cluster1, an excess of 0.15%). Ours, q > 35 au
/// at 50–250 au: Galaxy 0, Cluster1 0, Cluster2 0.25% (3 bodies), ratio 1.7.
///
/// **Detached SDOs, 60 < a < 200 au, 35 < q < 50 au**: Galaxy none, Cluster1
/// none, Cluster2 three (99, 137, 167 au). The K-S probabilities against
/// DES for Cluster2 are 0.056 (60–200 au) and 0.096 (60–500 au, four
/// bodies) against the published 0.84 and 0.82: NOT reproduced, with three
/// and four model bodies. The published Galaxy and Cluster1 values (1.3% and
/// 2.9%) cannot be formed: those runs have no body in the box at 10 Myr,
/// their detached SDOs being resonant dropouts of the later migration.
///
/// **Oort cloud** (Table 1, 0.93–2.7%): not comparable at 10 Myr; it forms
/// under the Galactic tide over the following Gyr.
#[test]
#[ignore = "three 10 Myr N-body runs, about an hour on 6 threads"]
fn cluster_stage_models() {
    let states = end_states();
    let counts: Vec<Census> = states.iter().map(census).collect();
    for ((name, system), c) in MODELS.iter().zip(&states).zip(&counts) {
        report(name, system, c);
    }
    let [galaxy, cluster1, cluster2] = &states;
    let [c_galaxy, c_cluster1, c_cluster2] = &counts[..] else {
        unreachable!()
    };

    // Neptune reaches "≃ 28 au" by the end of Stage 1.
    for system in &states {
        let a = planet_a(system, NEPTUNE);
        assert!((a - 27.9).abs() < 0.3, "a_N = {a:.2}");
    }

    // Fernández cloud.
    assert_eq!(c_galaxy.decoupled_pct[FERNANDEZ][WHOLE], 0.0);
    let fc1 = c_cluster1.all_pct[FERNANDEZ][WHOLE];
    let fc2 = c_cluster2.all_pct[FERNANDEZ][WHOLE];
    assert!((fc1 - 3.83).abs() < 0.6, "Cluster1 FC = {fc1:.2}% vs 7.4%");
    assert!((fc2 - 3.75).abs() < 0.6, "Cluster2 FC = {fc2:.2}% vs 6.9%");
    assert!((fc1 / 7.4 - 0.52).abs() < 0.08 && (fc2 / 6.9 - 0.54).abs() < 0.08);
    assert!(c_cluster1.decoupled_pct[FERNANDEZ][WHOLE] > 2.0);
    assert!(c_cluster2.decoupled_pct[FERNANDEZ][WHOLE] > 2.0);
    // Every source zone contributes in the cluster runs.
    for c in [c_cluster1, c_cluster2] {
        assert!(c.all_pct[FERNANDEZ][1..].iter().all(|&pct| pct > 1.5));
    }

    // Implant at 50–250 au by the close encounter.
    assert_eq!(c_galaxy.decoupled_pct[SCATTERED_DISK][WHOLE], 0.0);
    assert_eq!(c_cluster1.decoupled_pct[SCATTERED_DISK][WHOLE], 0.0);
    let implant = c_cluster2.decoupled_pct[SCATTERED_DISK][WHOLE];
    assert!((0.1..0.5).contains(&implant), "implant = {implant:.3}%");

    // Detached SDOs in the box compared with DES.
    assert!(detached_sdos(galaxy, 200.0).is_empty());
    assert!(detached_sdos(cluster1, 200.0).is_empty());
    let det = detached_sdos(cluster2, 200.0);
    assert!((2..=5).contains(&det.len()), "n = {}", det.len());
    let p200 = ks_test(&des_detached_a(200.0), &weighted_a(&det, true)).p;
    let p500 = ks_test(
        &des_detached_a(500.0),
        &weighted_a(&detached_sdos(cluster2, 500.0), true),
    )
    .p;
    assert!((0.02..0.2).contains(&p200), "p(60-200) = {p200:.3} vs 0.84");
    assert!((0.03..0.3).contains(&p500), "p(60-500) = {p500:.3} vs 0.82");
}

/// Encounter distances of the larger scan, au, and geometries per distance.
const SCAN_D_AU: [f64; 7] = [75.0, 100.0, 140.0, 175.0, 220.0, 300.0, 500.0];
const SCAN_GEOMETRIES: usize = 16;

/// One row of the distance scan.
struct ScanRow {
    d_au: f64,
    /// Detached SDOs (60 < a < 500 au, 35 < q < 50 au) pooled over geometries.
    n_detached: usize,
    /// Bodies decoupled at 50 < a < 250 au, percent of the disk per run.
    implanted_pct: f64,
    /// Biased K-S probabilities against DES: 60–200 au, 60–500 au, 100–500 au.
    p: [f64; 3],
}

fn scan() -> Vec<ScanRow> {
    let checkpoint = stored_checkpoint();
    let history = cluster1_history(FULL_RUN_STAR_SEED);
    let geometries = geometry_ensemble(SCAN_GEOMETRIES, 7);
    let runs = window_ensemble(
        &checkpoint,
        &history,
        &SCAN_D_AU,
        &geometries,
        &Settings::default(),
    );
    runs.iter()
        .map(|(d, systems)| {
            let pooled: Vec<_> = systems
                .iter()
                .flat_map(|s| detached_sdos(s, 500.0))
                .collect();
            let implanted: usize = systems
                .iter()
                .map(|s| select(s, (50.0, 250.0), (35.0, f64::INFINITY)).len())
                .sum();
            let weighted = weighted_a(&pooled, true);
            let p = [(60.0, 200.0), (60.0, 500.0), (100.0, 500.0)].map(|(lo, hi)| {
                let des: Vec<f64> = des_detached_a(hi).into_iter().filter(|&a| a > lo).collect();
                let model: Vec<(f64, f64)> = weighted
                    .iter()
                    .copied()
                    .filter(|m| m.0 > lo && m.0 < hi)
                    .collect();
                ks_test(&des, &model).p
            });
            ScanRow {
                d_au: *d,
                n_detached: pooled.len(),
                implanted_pct: 100.0 * implanted as f64 / (systems.len() * FULL_RUN_N_DISK) as f64,
                p,
            }
        })
        .collect()
}

/// The encounter distance that best matches, from 16 geometries at each of
/// seven distances through the stored checkpoint. Measured twice with the
/// same numbers: 191 s and 153 s on 6 threads.
///
/// ```text
///   d (au)   detached   implanted   K-S p     K-S p     K-S p
///            SDOs       50-250 au   60-200    60-500    100-500
///     75      130       1.031%      0.34      0.079     0.069
///    100       92       0.714%      0.18      0.098     0.070
///    140       60       0.411%      0.32      0.225     0.089
///    175       41       0.234%      0.060     0.097     0.38
///    220       34       0.172%      0.0046    0.010     0.24
///    300       26       0.068%      0.075     0.065     0.80
///    500        8       0.005%      -         <1e-4     0.0002
/// ```
///
/// - The implanted fraction falls steadily with distance and equals the
///   excess of Table 1 (0.15–0.17% of the disk) at d ≃ 220 au; at the
///   published 175 au it is 0.23% (ratio 1.4–1.6).
/// - The K-S probability against the DES detached SDOs over 60–500 au peaks
///   at 140 au (0.23); 175 au gives 0.10 and 0.06 over 60–200 au, against the
///   published 0.82 and 0.84. NOT reproduced. Distances from 75 to 175 au are
///   not separated by this test (the DES-biased model has an effective
///   sample of 5–10 bodies and no resonant dropouts at a < 100 au); 500 au
///   is excluded.
#[test]
#[ignore = "112 encounter-window runs, several minutes on 6 threads"]
fn encounter_distance_scan() {
    let started = Instant::now();
    let rows = scan();
    println!("scan time {:.0} s", started.elapsed().as_secs_f64());
    for r in &rows {
        println!(
            "d = {:>4} au: detached {:>3} over {SCAN_GEOMETRIES} runs, implanted {:.3}% of disk, K-S p 60-200 {:.4}, 60-500 {:.4}, 100-500 {:.4}",
            r.d_au, r.n_detached, r.implanted_pct, r.p[0], r.p[1], r.p[2]
        );
    }
    // Yield and implanted fraction fall with distance.
    assert!(rows.windows(2).all(|w| w[0].n_detached > w[1].n_detached));
    assert!(rows
        .windows(2)
        .all(|w| w[0].implanted_pct > w[1].implanted_pct));
    let at = |d: f64| rows.iter().find(|r| r.d_au == d).expect("distance");
    let implant_175 = at(175.0).implanted_pct;
    assert!(
        (0.17..0.30).contains(&implant_175),
        "implant(175 au) = {implant_175:.3}% vs 0.15-0.17%"
    );
    let implant_220 = at(220.0).implanted_pct;
    assert!(
        (0.13..0.22).contains(&implant_220),
        "implant(220 au) = {implant_220:.3}%"
    );
    // K-S over 60–500 au: best at 140 au, 175 au marginal, 500 au excluded.
    let best = rows
        .iter()
        .max_by(|a, b| a.p[1].total_cmp(&b.p[1]))
        .expect("rows");
    assert_eq!(best.d_au, 140.0);
    let p175 = at(175.0).p;
    assert!((0.03..0.2).contains(&p175[0]), "p(60-200) = {:.3}", p175[0]);
    assert!(
        (0.04..0.25).contains(&p175[1]),
        "p(60-500) = {:.3}",
        p175[1]
    );
    assert!(at(500.0).p[1] < 1.0e-3);
}
