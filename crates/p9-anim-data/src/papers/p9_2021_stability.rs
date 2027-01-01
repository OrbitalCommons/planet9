//! Film export for `p9-2021-stability`: the numbers its scene and ledger entry draw.
//!
//! The graded number is the semi-major-axis diffusion coefficient measured in
//! the paper's circular planar Sun + Neptune problem (300 particles per
//! perihelion at a = 500 AU for 1 Myr) against the paper's D_a formula
//! (Section 3.5 and the abstract). That run takes about a minute and a half, so it is
//! archived in `data/p9-2021-stability/` with the crate's single-orbit kick
//! experiment (the paper's own 500-run check of its diffusion step).

use crate::archive;
use crate::comparison::Comparison;
use p9_2021_stability::chirikov::OVERLAP_GLOBAL_CHAOS;
use p9_2021_stability::diffusion::{DiffusionInterval, measurement_from_ensemble};
use p9_2021_stability::nbody_validation::neptune_scattering_series;
use p9_2021_stability::resonance_chain::{build_resonance_chain, resonance_spacing};
use p9_2021_stability::stability::lyapunov_time_days;
use p9_core::analysis::resonance::{
    chirikov_overlap_parameter, critical_perihelion, neptune_diffusion_coefficient,
};
use p9_core::constants::YEAR_DAYS;
use p9_core::data::etno::BROWN_2017_SAMPLE;
use rand::{Rng, SeedableRng};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

/// Semi-major axis at which the headline critical perihelion is quoted, and
/// at which the resonance chain and the N-body particles are placed (AU).
const A_REF: f64 = 500.0;
/// Perihelia on either side of the boundary at `A_REF` (AU).
const Q_INSIDE: f64 = 33.0;
const Q_OUTSIDE: f64 = 50.0;
/// Integrator step (days) and snapshot cadence (steps) of the N-body check.
const DT_DAYS: f64 = 2500.0;
const SNAPSHOT_EVERY: usize = 40;
/// Snapshots skipped between drawn points of a track.
const THIN: usize = 12;
/// 2:j resonances bracketing `A_REF` (2:136 sits at 500.6 AU).
const J_MIN: i64 = 131;
const J_MAX: i64 = 141;

/// The archived diffusion and kick runs.
const ARCHIVE: &str = include_str!("../../data/p9-2021-stability/diffusion_300p_1myr.json");
/// Perihelia of the diffusion measurement, all inside the chaotic layer at
/// `A_REF` (q_crit = 41.5 AU there), and the one graded: the paper checks
/// its diffusion step at q = 35 AU (Section 3.5), so that is the perihelion
/// we grade at.
const Q_DIFFUSION: [f64; 5] = [31.0, 33.0, 35.0, 37.0, 39.0];
const Q_GRADED: f64 = 35.0;
/// Particles per perihelion, run length (yr), seeds, bootstrap resamples.
const N_DIFFUSION: usize = 300;
const T_DIFFUSION_YR: f64 = 1.0e6;
const SEED: u64 = 2021;
const N_BOOT: usize = 2000;
const BOOT_SEED: u64 = 1;
/// The paper's single-orbit check (Section 3.5): 500 runs, q = 35 AU,
/// a uniform in 500 ± 5 AU, mean aphelion-to-aphelion change 2.32 AU
/// against the theoretical half-width Δa/2 = 2.26 AU.
const N_KICKS: usize = 500;
const KICK_Q: f64 = 35.0;
const KICK_A: (f64, f64) = (495.0, 505.0);
const PUBLISHED_MEAN_KICK_AU: f64 = 2.32;
const PUBLISHED_HALF_WIDTH_AU: f64 = 2.26;

/// What the archive holds: the crate's bootstrap fits per perihelion and the
/// raw single-orbit kicks.
#[derive(Serialize, Deserialize)]
struct Archived {
    diffusion: Vec<Fitted>,
    kicks_au: Vec<f64>,
}

#[derive(Serialize, Deserialize)]
struct Fitted {
    q_au: f64,
    fit: DiffusionInterval,
    /// Particles whose a(t) series covers the whole run.
    n_full_length: usize,
}

/// Mean |Δa| of the kicks with a 95% percentile bootstrap interval.
fn mean_abs_with_interval(kicks: &[f64]) -> (f64, f64, f64) {
    let n = kicks.len();
    let mean_abs = |it: &mut dyn Iterator<Item = f64>| it.map(f64::abs).sum::<f64>() / n as f64;
    let central = mean_abs(&mut kicks.iter().copied());
    let mut rng = rand::rngs::StdRng::seed_from_u64(BOOT_SEED);
    let mut draws: Vec<f64> = (0..N_BOOT)
        .map(|_| mean_abs(&mut (0..n).map(|_| kicks[rng.gen_range(0..n)])))
        .collect();
    draws.sort_by(f64::total_cmp);
    let pick = |p: f64| draws[(p * (N_BOOT - 1) as f64).round() as usize];
    (central, pick(0.025), pick(0.975))
}

/// The diffusion measurement, its grade and the kick check.
fn diffusion_section() -> Value {
    let run: Archived = archive::result(ARCHIVE);
    let rows: Vec<Value> = run
        .diffusion
        .iter()
        .map(|f| {
            let formula = neptune_diffusion_coefficient(f.q_au);
            json!({
                "q_au": f.q_au,
                "d_measured": f.fit.d,
                "d_ci95": [f.fit.d_lo, f.fit.d_hi],
                "msd_exponent": f.fit.exponent,
                "d_formula": formula,
                "ratio": f.fit.d / formula,
                "formula_in_ci": (f.fit.d_lo..=f.fit.d_hi).contains(&formula),
                "n_particles": f.fit.n_series,
                "n_full_length": f.n_full_length,
            })
        })
        .collect();
    let graded = run
        .diffusion
        .iter()
        .find(|f| f.q_au == Q_GRADED)
        .expect("graded perihelion in the archive");
    let formula = neptune_diffusion_coefficient(Q_GRADED);
    let inside = (graded.fit.d_lo..=graded.fit.d_hi).contains(&formula);
    let note = format!(
        "the formula's {:.2e} AU²/yr lies {} our 95% bootstrap interval {:.2e}-{:.2e} \
         (300 planar Sun + Neptune orbits, a = 500 AU, q = 35 AU, 1 Myr); ours is {:.1}x",
        formula,
        if inside { "inside" } else { "outside" },
        graded.fit.d_lo,
        graded.fit.d_hi,
        graded.fit.d / formula
    );
    let comparison = Comparison::Interval {
        lower: graded.fit.d_lo,
        upper: graded.fit.d_hi,
    }
    .evaluate(formula, &note);

    let kicks = &run.kicks_au;
    assert_eq!(kicks.len(), N_KICKS, "archive holds one kick per run");
    let (mean_abs, lo, hi) = mean_abs_with_interval(kicks);
    let rms = (kicks.iter().map(|k| k * k).sum::<f64>() / kicks.len() as f64).sqrt();
    json!({
        "a_au": A_REF,
        "q_au": Q_DIFFUSION,
        "n_particles": N_DIFFUSION,
        "seed": SEED,
        "t_myr": T_DIFFUSION_YR / 1.0e6,
        "dt_days": DT_DAYS,
        "rows": rows,
        "q_graded_au": Q_GRADED,
        "d_measured_q35": graded.fit.d,
        "d_formula_q35": formula,
        "published_d_formula_q35": formula,
        "comparison": comparison,
        "kicks": {
            "q_au": KICK_Q,
            "a_range_au": [KICK_A.0, KICK_A.1],
            "n": N_KICKS,
            "mean_abs_au": mean_abs,
            "mean_abs_ci95": [lo, hi],
            "rms_au": rms,
            "published_mean_abs_au": PUBLISHED_MEAN_KICK_AU,
            "published_in_ci": (lo..=hi).contains(&PUBLISHED_MEAN_KICK_AU),
            "paper_half_width_au": PUBLISHED_HALF_WIDTH_AU,
            "d_from_rms_kick": rms * rms / (lyapunov_time_days(A_REF) / YEAR_DAYS),
        },
    })
}

/// The 2:j chain around `A_REF` at perihelion `q`: centres and half-widths.
fn chain(q: f64) -> Value {
    let members: Vec<Value> = build_resonance_chain(J_MIN, J_MAX, q)
        .iter()
        .map(|r| json!({"j": r.j, "a_au": r.a_nominal, "half_width_au": r.delta_a}))
        .collect();
    json!({
        "q_au": q,
        "overlap": chirikov_overlap_parameter(A_REF, q),
        "resonances": members,
    })
}

/// a(t) of a few test particles started at (`A_REF`, q) under Sun + Neptune,
/// with the measured and the analytic diffusion coefficient.
fn nbody(q: f64, seed: u64) -> Value {
    let t_total = 1.0e6 * YEAR_DAYS;
    let series = neptune_scattering_series(A_REF, q, 8, t_total, DT_DAYS, SNAPSHOT_EVERY, seed);
    let dt_yr = DT_DAYS * SNAPSHOT_EVERY as f64 / YEAR_DAYS;
    let measured = measurement_from_ensemble(A_REF, q, &series, dt_yr).map(|m| m.d_measured);
    let tracks: Vec<Vec<f64>> = series
        .iter()
        .map(|s| s.iter().step_by(THIN).copied().collect())
        .collect();
    json!({
        "q_au": q,
        "dt_myr": THIN as f64 * dt_yr / 1.0e6,
        "a_au": tracks,
        "d_measured": measured,
        "d_analytic": neptune_diffusion_coefficient(q),
    })
}

pub fn export() -> Value {
    let a: Vec<f64> = (0..=90).map(|k| 250.0 + 15.0 * k as f64).collect();
    let q_crit: Vec<f64> = a.iter().map(|&x| critical_perihelion(x)).collect();

    // q at which the overlap parameter reaches the standard-map global-chaos
    // threshold (s = 0.63), found by bisection on the crate's own parameter.
    let q_onset: Vec<f64> = a
        .iter()
        .map(|&x| {
            let (mut lo, mut hi) = (0.0, 120.0);
            for _ in 0..50 {
                let mid = 0.5 * (lo + hi);
                if chirikov_overlap_parameter(x, mid) > OVERLAP_GLOBAL_CHAOS {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        })
        .collect();

    let objects: Vec<Value> = BROWN_2017_SAMPLE
        .iter()
        .map(|o| {
            json!({
                "name": o.name,
                "a_au": o.a,
                "q_au": o.perihelion(),
                "chaotic": o.perihelion() < critical_perihelion(o.a),
                "in_boundary_plot": o.a >= a[0] && o.a <= *a.last().unwrap(),
            })
        })
        .collect();
    let n_chaotic = BROWN_2017_SAMPLE
        .iter()
        .filter(|o| o.perihelion() < critical_perihelion(o.a))
        .count();

    let diffusion = diffusion_section();
    json!({
        "a_ref_au": A_REF,
        "q_crit_headline_au": critical_perihelion(A_REF),
        "spacing_au": resonance_spacing((J_MIN + J_MAX) / 2),
        "lyapunov_time_yr": lyapunov_time_days(A_REF) / YEAR_DAYS,
        "boundary": {"a_au": a, "q_crit_au": q_crit, "q_onset_au": q_onset},
        "chains": [chain(Q_INSIDE), chain(Q_OUTSIDE)],
        "objects": objects,
        "n_objects": BROWN_2017_SAMPLE.len(),
        "n_chaotic": n_chaotic,
        "n_objects_in_plot": objects.iter().filter(|o| o["in_boundary_plot"] == true).count(),
        "n_chaotic_in_plot": objects.iter().filter(|o| o["in_boundary_plot"] == true && o["chaotic"] == true).count(),
        "n_objects_outside_plot": objects.iter().filter(|o| o["in_boundary_plot"] == false).count(),
        "nbody": [nbody(Q_INSIDE, 11), nbody(Q_OUTSIDE, 11)],
        "d_measured_q35": diffusion["d_measured_q35"],
        "published_d_formula_q35": diffusion["published_d_formula_q35"],
        "comparison": diffusion["comparison"],
        "diffusion": diffusion,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2021_stability::diffusion::bootstrap_diffusion;
    use p9_2021_stability::nbody_validation::{planar_scattering_series, single_orbit_kicks};

    /// Run the diffusion ensembles and the kick experiment (the archived run).
    fn compute() -> Archived {
        let t_total = T_DIFFUSION_YR * YEAR_DAYS;
        let dt_yr = DT_DAYS * SNAPSHOT_EVERY as f64 / YEAR_DAYS;
        let diffusion = Q_DIFFUSION
            .iter()
            .map(|&q| {
                let series = planar_scattering_series(
                    A_REF,
                    q,
                    N_DIFFUSION,
                    t_total,
                    DT_DAYS,
                    SNAPSHOT_EVERY,
                    SEED,
                );
                let full = series.iter().map(Vec::len).max().unwrap_or(0);
                Fitted {
                    q_au: q,
                    fit: bootstrap_diffusion(&series, dt_yr, N_BOOT, BOOT_SEED)
                        .expect("ensemble long enough to fit"),
                    n_full_length: series.iter().filter(|s| s.len() == full).count(),
                }
            })
            .collect();
        let kicks_au = single_orbit_kicks(KICK_Q, KICK_A.0, KICK_A.1, N_KICKS, DT_DAYS, SEED);
        Archived {
            diffusion,
            kicks_au,
        }
    }

    #[test]
    fn export_reads_the_archive() {
        let d = &export()["diffusion"];
        assert_eq!(d["rows"].as_array().map(Vec::len), Some(Q_DIFFUSION.len()));
        assert_eq!(d["kicks"]["n"], N_KICKS);
        assert!(d["comparison"]["within"].is_boolean());
    }

    /// Rerun the 5 x 300-particle diffusion ensembles and the 500 single-orbit
    /// kicks and compare them with the archive. Each ensemble is one seeded
    /// simulation, so the comparison is exact.
    #[test]
    #[ignore = "reruns 1500 one-million-year orbits, about a minute and a half"]
    fn regenerate_diffusion_archive() {
        let spec = Spec {
            paper_crate: "p9-2021-stability",
            file: "diffusion_300p_1myr.json",
            test: "papers::p9_2021_stability::tests::regenerate_diffusion_archive",
            inputs: json!({
                "diffusion": {"call": "nbody_validation::planar_scattering_series then diffusion::bootstrap_diffusion",
                              "a_au": A_REF, "q_au": Q_DIFFUSION, "n_particles": N_DIFFUSION,
                              "t_years": T_DIFFUSION_YR, "dt_days": DT_DAYS,
                              "snapshot_every": SNAPSHOT_EVERY, "seed": SEED,
                              "n_boot": N_BOOT, "boot_seed": BOOT_SEED},
                "kicks": {"call": "nbody_validation::single_orbit_kicks", "q_au": KICK_Q,
                          "a_au": [KICK_A.0, KICK_A.1], "n_particles": N_KICKS,
                          "dt_days": DT_DAYS, "seed": SEED},
            }),
            crate_pool_threads: None,
            count_tolerance: 0,
        };
        check_or_write(spec, ARCHIVE, || {
            serde_json::to_value(compute()).expect("serialises")
        });
    }
}
