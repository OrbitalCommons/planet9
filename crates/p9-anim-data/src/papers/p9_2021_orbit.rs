//! Film export for `p9-2021-orbit`: the numbers its scene and ledger entry draw.
//!
//! Both results are computed here from the crate: the clustering chance from
//! the paper's 11 objects and their detection-ensemble biases, and the orbit
//! posterior from the paper's emulator and MCMC rerun on its published
//! Table 2 likelihoods.

use p9_2021_orbit::bias::{BB21_CUTOFF, BiasConfig, discoveries, sample_biases, weighted_ensemble};
use p9_2021_orbit::published_grid::{
    EmulatorForm, Percentiles, PosteriorConfig, SemiMajorAxisPrior, orbit_posterior,
};
use p9_2021_orbit::sample::BB21_SAMPLE;
use p9_2021_orbit::statistical_measures::{
    BB21_ITERATIONS, BB21_PUBLISHED_CONFIDENCE, BB21_SIGMA_I_DEG, DISTANCE_BINS, DISTANCE_MAX,
    bb21_clustering_significance,
};
use p9_core::analysis::stats::p_value_to_sigma;
use p9_core::constants::{DEG2RAD, GM_SUN, RAD2DEG, TWO_PI};
use p9_core::types::{OrbitalElements, elements_to_cartesian, true_to_mean_anomaly};
use serde_json::{Value, json};

const SEED: u64 = 2021;
/// Posterior draws shown in the scene.
const N_POSTERIOR: usize = 1500;
/// Points along each drawn orbit.
const N_PATH: usize = 120;

/// The orbit projected on the ecliptic plane, as (x, y) in AU.
fn orbit_path(elements: &OrbitalElements) -> Vec<(f64, f64)> {
    (0..=N_PATH)
        .map(|k| {
            let nu = TWO_PI * k as f64 / N_PATH as f64;
            let at = OrbitalElements {
                mean_anomaly: true_to_mean_anomaly(elements.e, nu),
                ..*elements
            };
            let pos = elements_to_cartesian(&at, GM_SUN).pos;
            (pos.x, pos.y)
        })
        .collect()
}

fn interval(p: &Percentiles) -> Value {
    json!({"median": p.p50, "plus": p.p84 - p.p50, "minus": p.p50 - p.p16})
}

pub fn export() -> Value {
    let config = BiasConfig::paper();
    let (ensemble, sheppard_weight) = weighted_ensemble(&discoveries(BB21_CUTOFF), &config);
    let maps = sample_biases(&BB21_SAMPLE, &ensemble, &config);
    let sig = bb21_clustering_significance(
        &BB21_SAMPLE,
        &maps,
        BB21_SIGMA_I_DEG * DEG2RAD,
        BB21_ITERATIONS,
        SEED,
    );
    let n = BB21_SAMPLE.len();
    let paper_p = 1.0 - BB21_PUBLISHED_CONFIDENCE;

    let edges: Vec<f64> = (0..=DISTANCE_BINS)
        .map(|k| DISTANCE_MAX * k as f64 / DISTANCE_BINS as f64)
        .collect();
    let width = DISTANCE_MAX / DISTANCE_BINS as f64;
    let density: Vec<f64> = sig
        .null_distance_counts
        .iter()
        .map(|&c| c as f64 / (sig.n_iterations as f64 * width))
        .collect();

    let post = orbit_posterior(&PosteriorConfig {
        emulator: EmulatorForm::PerihelionAu,
        ..PosteriorConfig::quick(SemiMajorAxisPrior::Uniform)
    });
    let stride = (post.samples.len() / N_POSTERIOR).max(1);
    let samples: Vec<Value> = post
        .samples
        .iter()
        .step_by(stride)
        .take(N_POSTERIOR)
        .map(|s| {
            json!({
                "mass": s[0],
                "a": s[1],
                "e": s[2],
                "q": s[1] * (1.0 - s[2]),
                "i_deg": s[3],
            })
        })
        .collect();

    let (a9, e9, i9) = (post.a.p50, post.e.p50, post.i_deg.p50);
    let (varpi9, omega9) = (post.varpi_deg.p50, post.omega_deg.p50);
    let p9_elements = OrbitalElements {
        a: a9,
        e: e9,
        i: i9 * DEG2RAD,
        omega: (varpi9 - omega9) * DEG2RAD,
        omega_big: omega9 * DEG2RAD,
        mean_anomaly: 0.0,
    };

    let etnos: Vec<Value> = BB21_SAMPLE
        .iter()
        .map(|o| {
            json!({
                "name": o.name,
                "a": o.a,
                "e": o.e,
                "q": o.perihelion(),
                "varpi_deg": o.longitude_of_perihelion() * RAD2DEG,
                "path": orbit_path(&o.elements()),
            })
        })
        .collect();
    let [x, y, _, _] = sig.observed_mean;

    json!({
        "n_sample": n,
        "paper_n_sample": n,
        "n_ensemble": ensemble.len(),
        "sheppard_weight": sheppard_weight,
        "observed_distance": sig.observed_distance(),
        "mean_varpi_deg": y.atan2(x).to_degrees().rem_euclid(360.0),
        "p_bias": sig.p_distance,
        "confidence_bias": sig.confidence(),
        "sigma_bias": p_value_to_sigma(sig.p_distance),
        "p_mahalanobis": sig.p_mahalanobis,
        "paper_p": paper_p,
        "paper_confidence": BB21_PUBLISHED_CONFIDENCE,
        "paper_sigma": p_value_to_sigma(paper_p),
        "null_distance": {"edges": edges, "density": density},
        "posterior": {
            "mass": interval(&post.mass),
            "a": interval(&post.a),
            "e": interval(&post.e),
            "i": interval(&post.i_deg),
            "q": interval(&post.q),
            "samples": samples,
        },
        "mass": post.mass.p50,
        "a": a9,
        "e": e9,
        "i": i9,
        "q": post.q.p50,
        "varpi_deg": varpi9,
        "omega_deg": omega9,
        "p9_path": orbit_path(&p9_elements),
        "etnos": etnos,
    })
}
