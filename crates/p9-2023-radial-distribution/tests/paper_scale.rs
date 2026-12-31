//! The long runs: the three models from t = 0 through the 10 Myr cluster
//! stage, and the larger encounter-distance scan. Run with
//! `cargo test --release -p p9-2023-radial-distribution -- --ignored`.
//!
//! `P9_NESVORNY_DUMP_DIR=<dir>` makes `cluster_stage_models` write its end
//! states and the stored checkpoint (`data/cluster1_checkpoint_5p15myr.csv`)
//! to `<dir>`; `P9_NESVORNY_LOAD_DIR=<dir>` makes it read end states written
//! that way instead of integrating, to re-check the assertions in seconds.

use p9_2023_radial_distribution::census::{census, detached_sdos, select, Census, TARGETS_AU};
use p9_2023_radial_distribution::counting::{
    equal_rate_p, poisson_mean_interval, CONFIDENCE, PUBLISHED_CLUSTER2_IMPLANTED,
};
use p9_2023_radial_distribution::des::{des_detached_a, ks_test, weighted_a};
use p9_2023_radial_distribution::experiment::{
    archived_cluster_stage_models, checkpoint_file_text, cluster1_history, geometry_ensemble,
    run_models, stored_checkpoint, window_ensemble, FULL_RUN_DISK_SEED, FULL_RUN_N_DISK,
    FULL_RUN_STAR_SEED,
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

/// Fresh depth-20 audit: 3312 s on six threads, one unresolved in Galaxy,
/// none in Cluster1/2. The old depth-8/private-step run took 2823 s.
/// Implant counts changed 3 -> 7 of 1200 (0.25% -> 0.583%); the difference
/// is the same order as the signal. Both are compatible with the published
/// 0.34% under central 95% Garwood Poisson intervals, excluding zero.
/// FC counts changed 46/45 -> 48/42; Sedna-like 3/1 -> 2/6. These are not
/// reproducible single-seed predictions more precisely than counting noise.
/// The Poisson diagnostics assume independent counts and do not establish
/// integration convergence or remove the 10 Myr vs 4.6 Gyr scope mismatch.
#[test]
#[ignore = "three 10 Myr N-body runs, about an hour on 6 threads"]
fn cluster_stage_models() {
    let states = end_states();
    let counts: Vec<Census> = states.iter().map(census).collect();
    for ((name, system), c) in MODELS.iter().zip(&states).zip(&counts) {
        report(name, system, c);
    }
    check_cluster_counts(&states);
}

/// Recheck the new statistical assertions from saved, bit-exact end states;
/// this does not claim to rerun the expensive integration.
#[test]
fn archived_cluster_counts_have_poisson_support() {
    check_cluster_counts(&archived_cluster_stage_models());
}

fn check_cluster_counts(states: &[System; 3]) {
    let counts: Vec<Census> = states.iter().map(census).collect();
    let [galaxy, cluster1, cluster2] = states;
    let [c_galaxy, c_cluster1, c_cluster2] = &counts[..] else {
        unreachable!()
    };

    // Neptune reaches "≃ 28 au" by the end of Stage 1.
    for system in states {
        let a = planet_a(system, NEPTUNE);
        assert!((a - 27.9).abs() < 0.3, "a_N = {a:.2}");
    }

    let n = c_cluster2.n_source[WHOLE];
    assert_eq!(n, FULL_RUN_N_DISK);
    let count = |c: &Census, target: usize, source: usize, detached: bool| {
        let pct = if detached {
            c.decoupled_pct[target][source]
        } else {
            c.all_pct[target][source]
        };
        (pct * c.n_source[source] as f64 / 100.0).round() as usize
    };
    let alpha = 1.0 - CONFIDENCE;
    // The FC deficit remains real on this stated Poisson counting scale;
    // do not pin fractions to a narrow band around one previous seed result.
    for (c, published, old) in [(c_cluster1, 0.074, 46), (c_cluster2, 0.069, 45)] {
        let k = count(c, FERNANDEZ, WHOLE, false);
        let [lo, hi] = poisson_mean_interval(k, CONFIDENCE);
        assert!(
            lo > 0.0 && hi < published * n as f64,
            "FC count {k}, 95% interval [{lo}, {hi}], paper mean {}",
            published * n as f64
        );
        assert!(equal_rate_p(old, k) >= alpha);
        for source in 1..c.n_source.len() {
            assert!(poisson_mean_interval(count(c, FERNANDEZ, source, false), CONFIDENCE)[0] > 0.0);
        }
    }
    // Galaxy has one unresolved orbit in the new full run. Its absence from
    // a counted population is not evidence for a physical loss.
    assert!(equal_rate_p(0, count(c_galaxy, FERNANDEZ, WHOLE, true)) >= alpha);
    let k = count(c_cluster2, SCATTERED_DISK, WHOLE, true);
    let [lo, hi] = poisson_mean_interval(k, CONFIDENCE);
    let paper_mean = PUBLISHED_CLUSTER2_IMPLANTED * n as f64;
    assert!(
        (lo..=hi).contains(&paper_mean),
        "implant {k}/{n}: paper mean {paper_mean} outside [{lo}, {hi}]"
    );
    assert!(lo > 0.0, "implant must exclude a zero Poisson rate at 95%");
    assert!(equal_rate_p(3, k) >= alpha);
    // Old/new zero controls and small detached/Sedna populations are compared
    // by an exact conditional equal-rate test, not exact count windows.
    for (system, old_detached, old_sedna) in [(galaxy, 0, 0), (cluster1, 0, 3), (cluster2, 3, 1)] {
        assert!(equal_rate_p(old_detached, detached_sdos(system, 200.0).len()) >= alpha);
        assert!(
            equal_rate_p(
                old_sedna,
                select(system, (300.0, 800.0), (60.0, 100.0)).len()
            ) >= alpha
        );
    }
    // Published absence of Sedna-like objects in Cluster1 is not reproduced.
    assert!(
        poisson_mean_interval(
            select(cluster1, (300.0, 800.0), (60.0, 100.0)).len(),
            CONFIDENCE
        )[0] > 0.0
    );
    // KS p-values from a handful of bodies are reported, not pinned to a band
    // around the earlier result. They are neither population rates nor targets
    // to which a Poisson interval can be applied.
    for a_max in [200.0, 500.0] {
        let p = ks_test(
            &des_detached_a(a_max),
            &weighted_a(&detached_sdos(cluster2, a_max), true),
        )
        .p;
        assert!(p.is_finite() && (0.0..=1.0).contains(&p));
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

/// The encounter distance that best matches, from 16 geometries at each of
/// seven distances through the historical stored checkpoint. Depth-20 audit:
/// 186.8 s on six threads, zero unresolved. Supersedes the old 191/153 s runs
/// (at 175 au: 41 detached, 0.234% implanted, K-S 0.060/0.097/0.38).
///
/// ```text
///   d (au) detached implanted%  K-S 60-200  K-S 60-500 K-S 100-500
///     75      131     1.036       .3232       .0728      .0726
///    100       92     0.724       .1871       .1024      .0625
///    140       61     0.406       .2676       .1867      .0732
///    175       42     0.245       .0473       .0784      .4375
///    220       33     0.167       .0050       .0109      .2488
///    300       26     0.068       .0750       .0650      .7994
///    500        8     0.005          -       <1e-4      .0002
/// ```
///
/// The 175 au window still misses the published K-S probabilities 0.84/0.82.
/// These correlated geometry trials are distinct from the full 10 Myr
/// Cluster2 run and its total implantation fraction. Their pooled counts
/// cannot establish independent-sample Poisson confidence for the physical
/// encounter model. The 60–500 au K-S maximum remains at 140 au.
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
    // Geometry trials share initial particles, so pooled-count Poisson
    // checks are descriptive regression diagnostics, not calibrated physical
    // confidence for independent samples. Old counts were 45 and 33.
    for (d, old) in [(175.0, 45), (220.0, 33)] {
        let count = (at(d).implanted_pct / 100.0 * (SCAN_GEOMETRIES * FULL_RUN_N_DISK) as f64)
            .round() as usize;
        assert!(equal_rate_p(old, count) >= 1.0 - CONFIDENCE);
    }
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
