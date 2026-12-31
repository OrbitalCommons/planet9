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

#[test]
#[ignore = "three 10 Myr N-body runs, about an hour on 6 threads"]
fn cluster_stage_models() {
    let states = end_states();
    let counts: Vec<Census> = states.iter().map(census).collect();
    for ((name, system), c) in MODELS.iter().zip(&states).zip(&counts) {
        report(name, system, c);
    }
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
}
