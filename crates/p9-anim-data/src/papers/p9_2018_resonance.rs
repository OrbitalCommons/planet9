//! Film export for `p9-2018-resonance`: the numbers its scene and ledger entry draw.
//!
//! Bailey, Brown & Batygin (2018) ask which commensurabilities a scattered
//! disk actually occupies under an eccentric Planet Nine, and whether the
//! observed objects can then pin down Planet Nine's semimajor axis. This export
//! runs the crate's planar N-body census at reduced scale (seven Planet Nine
//! eccentricities in parallel, 0.4 Myr instead of 4 Gyr), classifies each
//! particle by libration of its resonant angle, and computes the crate's
//! implied-a9 distributions for the six Batygin & Brown (2016) objects with
//! the Farey F5 catalogue and with the full catalogue.
//!
//! The ledger grades the paper's one number: P(N/1 or N/2)^6 < 0.05 for six
//! independently drawn resonant objects (Sec. 4, Fig. 5). Fig. 5 draws the
//! fraction per e9, so the graded value is, over the seven e9, the largest
//! sixth power of the fraction's two-sided 95% Clopper-Pearson upper limit,
//! compared with the paper's limit. The 100-particle scene runs are too few
//! for that (9 of 21 at e9 = 0.7 allows 0.66, and 0.66^6 > 0.05), so the
//! graded census reruns each e9 at the crate's paper-scale 400 particles,
//! with the same length and sampling, about 30 s at three threads; it is
//! archived in `data/p9-2018-resonance/census_0p4myr.json`.

use std::thread;

use crate::archive;
use crate::comparison::Comparison;
use p9_2018_resonance::probability_analysis::{
    compare_distributions, observed_kbo_axes, p_all_simple,
};
use p9_2018_resonance::resonance_catalog::{
    Resonance, extended_catalog, farey_f5, resonant_angle_from_angles,
};
use p9_2018_resonance::simulation::{
    ResonanceRunResult, ResonanceSimConfig, classify_particle, run_planar_simulation,
};
use p9_core::constants::{GYR_DAYS, YEAR_DAYS};
use p9_core::units::au;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

/// Archived paper-scale census (see [`crate::archive`]).
const CENSUS_ARCHIVE: &str = include_str!("../../data/p9-2018-resonance/census_0p4myr.json");

/// Planet Nine eccentricities run in parallel.
const E9: [f64; 7] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7];
/// Particles per run.
const N_PARTICLES: usize = 100;
/// Run length (years).
const T_YR: f64 = 4.0e5;
/// Resonant-angle samples per run.
const N_SAMPLES: f64 = 150.0;
/// Bailey+ (2018), Sec. 4 and the Fig. 5 caption: the probability that six
/// independently chosen objects all have N/1 or N/2 period ratios,
/// P(P9/P in {N/1, N/2})^6, "is less than 0.05". Fig. 5 plots the
/// single-object fraction against e9 = 0.1 to 0.7.
const PUBLISHED_P_ALL6_UPPER_BOUND: f64 = 0.05;

struct Run {
    e9: f64,
    a_p9: f64,
    result: ResonanceRunResult,
}

fn run(e9: f64, seed: u64, n_particles: usize) -> Run {
    let config = ResonanceSimConfig {
        n_particles,
        t_total: T_YR * YEAR_DAYS,
        angle_sample_interval: T_YR / N_SAMPLES * YEAR_DAYS,
        ..ResonanceSimConfig::quick_test(e9)
    };
    let result = run_planar_simulation(&config, seed);
    Run {
        e9,
        a_p9: config.a_p9,
        result,
    }
}

/// One eccentricity run of the graded census, as archived.
#[derive(Serialize, Deserialize)]
struct CensusRun {
    e9: f64,
    n_particles: usize,
    n_resonant: usize,
    n_simple: usize,
}

/// The graded census: each e9 run at the crate's paper-scale particle count
/// (`ResonanceSimConfig::for_eccentricity`), same length and sampling as the
/// scene's runs, classified by libration.
#[cfg(test)]
fn census() -> Vec<CensusRun> {
    let runs: Vec<Run> = thread::scope(|s| {
        let handles: Vec<_> = E9
            .iter()
            .enumerate()
            .map(|(k, &e)| {
                let n = ResonanceSimConfig::for_eccentricity(e).n_particles;
                s.spawn(move || run(e, 2018 + k as u64, n))
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let catalog = extended_catalog();
    runs.iter()
        .map(|r| {
            let classes: Vec<Resonance> = r
                .result
                .particle_series
                .iter()
                .filter_map(|series| {
                    classify_particle(series, &r.result.p9_samples, r.a_p9, &catalog)
                })
                .map(|(res, _)| res)
                .collect();
            CensusRun {
                e9: r.e9,
                n_particles: r.result.total_count,
                n_resonant: classes.len(),
                n_simple: classes.iter().filter(|res| res.is_simple()).count(),
            }
        })
        .collect()
}

/// Two-sided 95% Clopper-Pearson upper limit on a binomial fraction k/n: the
/// p at which P(X <= k | n, p) = 0.025 (1 when k = n), found by bisection.
fn clopper_pearson_upper(k: usize, n: usize) -> f64 {
    if k >= n {
        return 1.0;
    }
    let cdf = |p: f64| {
        let mut pmf = (1.0 - p).powi(n as i32);
        let mut sum = pmf;
        for i in 0..k {
            pmf *= (n - i) as f64 / (i + 1) as f64 * p / (1.0 - p);
            sum += pmf;
        }
        sum
    };
    let (mut lo, mut hi) = (k as f64 / n as f64, 1.0);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if cdf(mid) > 0.025 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Resonant angle history (degrees) of one particle in one resonance.
fn angle_series(run: &Run, idx: usize, res: &Resonance) -> (Vec<f64>, Vec<f64>) {
    let n = run.result.p9_samples.len();
    let mut t = Vec::new();
    let mut phi = Vec::new();
    for (k, s) in run.result.particle_series[idx].iter().enumerate() {
        if let Some(s) = s {
            let p9 = &run.result.p9_samples[k];
            let angle = resonant_angle_from_angles(s.lambda, p9.lambda, s.varpi, res);
            t.push(T_YR * k as f64 / (n - 1) as f64 / 1e3);
            phi.push(angle.to_degrees());
        }
    }
    (t, phi)
}

pub fn export() -> Value {
    let runs: Vec<Run> = thread::scope(|s| {
        let handles: Vec<_> = E9
            .iter()
            .enumerate()
            .map(|(k, &e)| s.spawn(move || run(e, 2018 + k as u64, N_PARTICLES)))
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let catalog = extended_catalog();
    let kbo_axes = observed_kbo_axes();
    let mut resonant = Vec::new();
    let mut n_total = 0usize;
    let mut n_simple = 0usize;
    let mut per_e = Vec::new();
    // One librating example of each kind, for the resonant-angle panel.
    let mut example_simple: Option<(usize, usize, Resonance, f64)> = None;
    let mut example_high: Option<(usize, usize, Resonance, f64)> = None;
    for (ri, r) in runs.iter().enumerate() {
        let (mut simple_e, mut res_e) = (0usize, 0usize);
        for (idx, series) in r.result.particle_series.iter().enumerate() {
            n_total += 1;
            let Some((res, amp)) =
                classify_particle(series, &r.result.p9_samples, r.a_p9, &catalog)
            else {
                continue;
            };
            let live: Vec<f64> = series.iter().flatten().map(|s| s.a).collect();
            let a_mean = live.iter().sum::<f64>() / live.len() as f64;
            res_e += 1;
            if res.is_simple() {
                simple_e += 1;
            }
            let slot = if res.is_simple() {
                &mut example_simple
            } else {
                &mut example_high
            };
            if slot.is_none_or(|(_, _, _, best)| amp < best) {
                *slot = Some((ri, idx, res, amp));
            }
            resonant.push(json!({
                "e9": r.e9,
                "p": res.p,
                "q": res.q,
                "a_mean_au": a_mean,
                "a_res_au": (res.semimajor_axis_typed(r.a_p9) / au(1.0)).value,
                "amplitude_deg": amp.to_degrees(),
                "simple": res.is_simple(),
            }));
        }
        n_simple += simple_e;
        per_e.push(json!({
            "e9": r.e9,
            "n_particles": r.result.total_count,
            "n_survivors": r.result.active_count,
            "n_resonant": res_e,
            "n_simple": simple_e,
        }));
    }
    let n_resonant = resonant.len();
    let p_simple = n_simple as f64 / n_resonant.max(1) as f64;

    // The graded number comes from the archived paper-scale census, not the
    // scene's 100-particle runs: per e9, the fraction's 95% upper limit,
    // raised to the sixth power, and its largest value over e9.
    let census_runs: Vec<CensusRun> = archive::result(CENSUS_ARCHIVE);
    assert_eq!(census_runs.len(), E9.len(), "census holds every e9 run");
    let mut p_all6_upper95_max_e9 = 0.0f64;
    let census: Vec<Value> = census_runs
        .iter()
        .map(|c| {
            let frac = c.n_simple as f64 / c.n_resonant.max(1) as f64;
            let upper = clopper_pearson_upper(c.n_simple, c.n_resonant);
            let all6_upper = p_all_simple(upper, kbo_axes.len());
            p_all6_upper95_max_e9 = p_all6_upper95_max_e9.max(all6_upper);
            json!({
                "e9": c.e9,
                "n_particles": c.n_particles,
                "n_resonant": c.n_resonant,
                "n_simple": c.n_simple,
                "p_simple": frac,
                "p_simple_upper95": upper,
                "p_all6": p_all_simple(frac, kbo_axes.len()),
                "p_all6_upper95": all6_upper,
            })
        })
        .collect();
    let within = p_all6_upper95_max_e9 <= PUBLISHED_P_ALL6_UPPER_BOUND;
    let comparison = Comparison::UpperLimit(PUBLISHED_P_ALL6_UPPER_BOUND).evaluate(
        p_all6_upper95_max_e9,
        if within {
            "95% upper limit, worst of seven eccentricities; 0.4 Myr here, 4 Gyr in the \
             paper; any librating particle, not only confined ones"
        } else {
            "95% upper limit above the bound at some eccentricity; 0.4 Myr here, 4 Gyr in \
             the paper; any librating particle, not only confined ones"
        },
    );

    let example = |slot: Option<(usize, usize, Resonance, f64)>| -> Value {
        match slot {
            Some((ri, idx, res, amp)) => {
                let (t, phi) = angle_series(&runs[ri], idx, &res);
                json!({"p": res.p, "q": res.q, "e9": runs[ri].e9,
                       "amplitude_deg": amp.to_degrees(), "t_kyr": t, "phi_deg": phi})
            }
            None => Value::Null,
        }
    };

    // Resonance locations for Planet Nine at 600 AU inside the particle range.
    let a_p9 = runs[0].a_p9;
    let locations = |cat: &[Resonance]| -> Vec<Value> {
        cat.iter()
            .filter(|r| r.period_ratio() < 1.0)
            .map(|r| (r, (r.semimajor_axis_typed(a_p9) / au(1.0)).value))
            .filter(|(_, a)| (100.0..=600.0).contains(a))
            .map(|(r, a)| json!({"p": r.p, "q": r.q, "a_au": a, "simple": r.is_simple()}))
            .collect()
    };

    let cmp = compare_distributions(&kbo_axes);

    json!({
        "a_p9": a_p9,
        "t_kyr": T_YR / 1e3,
        "per_e9": per_e,
        "n_total": n_total,
        "n_resonant": n_resonant,
        "n_simple": n_simple,
        "p_simple": p_simple,
        "p_all6": p_all_simple(p_simple, kbo_axes.len()),
        "census": census,
        "p_all6_upper95_max_e9": p_all6_upper95_max_e9,
        "comparison": comparison,
        "resonant": resonant,
        "example_simple": example(example_simple),
        "example_high": example(example_high),
        "catalog_f5": locations(&farey_f5()),
        "catalog_full": locations(&catalog),
        // Derive the implemented catalogue limits rather than duplicating
        // the arguments of reproduction resonance_catalog::extended_catalog.
        "catalog_p_max": catalog.iter().map(|r| r.p).max().unwrap(),
        "catalog_q_max": catalog.iter().map(|r| r.q).max().unwrap(),
        "published_p_all6_upper_bound": PUBLISHED_P_ALL6_UPPER_BOUND,
        "published_run_gyr": ResonanceSimConfig::for_eccentricity(E9[0]).t_total / GYR_DAYS,
        "kbo_axes": kbo_axes,
        "a9_dist": {
            "a9_au": cmp.f5_distribution.bins,
            "f5": cmp.f5_distribution.density,
            "full": cmp.ext_distribution.density,
        },
        "f5_peak_a9": cmp.f5_peak_a9,
        "f5_peak_to_mean": cmp.f5_peak_to_mean,
        "full_peak_a9": cmp.ext_peak_a9,
        "full_peak_to_mean": cmp.ext_peak_to_mean,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};

    #[test]
    fn clopper_pearson_matches_closed_forms() {
        // k = 0: the upper limit solves (1 - p)^n = 0.025.
        let closed = 1.0 - 0.025f64.powf(1.0 / 10.0);
        assert!((clopper_pearson_upper(0, 10) - closed).abs() < 1e-9);
        // k = n - 1: it solves 1 - p^n = 0.025.
        let closed = 0.975f64.powf(1.0 / 10.0);
        assert!((clopper_pearson_upper(9, 10) - closed).abs() < 1e-9);
        assert_eq!(clopper_pearson_upper(5, 5), 1.0);
    }

    /// Rerun the seven paper-scale census runs and compare their counts
    /// with the archive. Each run is seeded and single-threaded, so the
    /// comparison is exact.
    #[test]
    #[ignore = "reruns the archived census, about a minute"]
    fn regenerate_census_archive() {
        let spec = Spec {
            paper_crate: "p9-2018-resonance",
            file: "census_0p4myr.json",
            test: "papers::p9_2018_resonance::tests::regenerate_census_archive",
            inputs: json!({"call": "run_planar_simulation per e9, classify_particle on extended_catalog()",
                           "e9": E9, "seeds": (0..E9.len()).map(|k| 2018 + k as u64).collect::<Vec<_>>(),
                           "n_particles": "ResonanceSimConfig::for_eccentricity(e9).n_particles",
                           "t_years": T_YR, "angle_samples": N_SAMPLES}),
            crate_pool_threads: Some(E9.len()),
            count_tolerance: 0,
        };
        check_or_write(spec, CENSUS_ARCHIVE, || {
            serde_json::to_value(census()).expect("serialises")
        });
    }
}
