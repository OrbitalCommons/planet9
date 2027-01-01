//! Film export for `p9-2026-apsidal-clustering`: the numbers its scene and ledger entry draw.
//!
//! The crate's 21- and 25-object samples are synthetic stand-ins tuned to the
//! published significances, so they are not drawn. The graded number is the
//! paper's Sect. 6 simple method on its 21-object SCT25 sample. Our von Mises
//! fit on ϖ with a likelihood-ratio significance (not the paper's conditional
//! likelihood) is context: it is run on the real vetted sample, before and
//! after the two 2025 discoveries, and on BB21 and SCT25.

use p9_2025_new_discoveries::discoveries::{ammonite, of201};
use p9_2026_apsidal_clustering::estimator::{fit, log_likelihood_ratio};
use p9_2026_apsidal_clustering::samples::{
    SCT26_ADDITIONS, bb21_varpi, sct25_varpi, stable_21, stable_25, vetted_etno_varpi,
};
use p9_2026_apsidal_clustering::significance::{lambda_to_p_value, sigma};
use p9_2026_apsidal_clustering::simple::simple_method;
use p9_2026_apsidal_clustering::{PUBLISHED_SIGMA_21, PUBLISHED_SIGMA_25};
use p9_core::analysis::circular::bessel_i0;
use p9_core::analysis::stats::p_value_to_sigma;
use p9_core::constants::{DEG2RAD, RAD2DEG, TWO_PI};
use serde_json::{Value, json};

/// One sample through the estimator: the fit, each object's contribution to
/// the log-likelihood ratio, both significance conventions, and the fitted
/// von Mises density for drawing.
fn analyse(varpi: &[f64]) -> Value {
    let f = fit(varpi);
    let p = lambda_to_p_value(f.lambda);
    let lon_deg: Vec<f64> = (0..=180).map(|k| 2.0 * k as f64).collect();
    let norm = TWO_PI * bessel_i0(f.kappa);
    let density: Vec<f64> = lon_deg
        .iter()
        .map(|&l| (f.kappa * (l * DEG2RAD - f.mu).cos()).exp() / norm)
        .collect();
    let votes: Vec<f64> = varpi
        .iter()
        .map(|&w| log_likelihood_ratio(&[w], f.mu, f.kappa))
        .collect();
    json!({
        "n": f.n,
        "varpi_deg": varpi.iter().map(|v| v.rem_euclid(TWO_PI) * RAD2DEG).collect::<Vec<_>>(),
        "votes": votes,
        "mu_deg": f.mu.rem_euclid(TWO_PI) * RAD2DEG,
        "kappa": f.kappa,
        "r_bar": f.r_bar,
        "lambda": f.lambda,
        "p": p,
        "sigma_two_sided": sigma(f.lambda),
        "lon_deg": lon_deg,
        "density": density,
    })
}

/// Table 1, "Simple" row: the simple method's significance for BB21 and
/// SCT25 (SCT26: 1.6σ, not reproducible here).
const PUBLISHED_SIMPLE_BB21: f64 = 2.5;
const PUBLISHED_SIMPLE_SCT25: f64 = 2.8;
/// Monte Carlo trials and seed for the simple method.
const SIMPLE_TRIALS: usize = 400_000;
const SIMPLE_SEED: u64 = 2026;

/// The paper's own BB21 and SCT25 samples (from the archived Siraj et al.
/// 2025a Table 1) through the paper's Sect. 6 simple method and through our
/// von Mises statistic. The ledger grades SCT25's simple-method σ against
/// Table 1's Simple column; BB21 is context. The headline 2.7σ/1.9σ is the
/// 3D conditional likelihood, which needs inputs not printed anywhere.
fn paper_samples() -> Value {
    let one = |varpi: &[f64], published_simple: f64| {
        let s = simple_method(varpi, SIMPLE_TRIALS, SIMPLE_SEED);
        let f = fit(varpi);
        json!({
            "n": varpi.len(),
            "simple_r": s.r,
            "simple_mu_deg": s.mu.rem_euclid(TWO_PI) * RAD2DEG,
            "simple_sigma_circ_deg": s.sigma_circ * RAD2DEG,
            "simple_p": s.p,
            "simple_sigma": s.sigma,
            "published_simple_sigma": published_simple,
            "von_mises_sigma_two_sided": sigma(f.lambda),
        })
    };
    json!({
        "bb21": one(&bb21_varpi(), PUBLISHED_SIMPLE_BB21),
        "sct25": one(&sct25_varpi(), PUBLISHED_SIMPLE_SCT25),
        "sct26_additions": SCT26_ADDITIONS,
        "simple_trials": SIMPLE_TRIALS,
    })
}

pub fn export() -> Value {
    let real = vetted_etno_varpi();
    let mut real_plus = real.clone();
    real_plus.push(of201().etno.longitude_of_perihelion());
    real_plus.push(ammonite().etno.longitude_of_perihelion());

    let before = fit(&real);
    let after = fit(&real_plus);
    let p_after = lambda_to_p_value(after.lambda);
    let samples = paper_samples();

    json!({
        // Graded: the Sect. 6 simple method on SCT25 against Table 1.
        "simple_sigma_sct25": samples["sct25"]["simple_sigma"],
        "published_simple_sigma_sct25": PUBLISHED_SIMPLE_SCT25,
        "simple_sigma_bb21": samples["bb21"]["simple_sigma"],
        "published_simple_sigma_bb21": PUBLISHED_SIMPLE_BB21,
        "real": analyse(&real),
        "real_plus": analyse(&real_plus),
        "sigma_real_two_sided": sigma(before.lambda),
        "sigma_real_plus_two_sided": sigma(after.lambda),
        "sigma": p_value_to_sigma(p_after),
        "paper_sigma21": PUBLISHED_SIGMA_21,
        "paper_sigma25": PUBLISHED_SIGMA_25,
        "paper_n_before": stable_21().len(),
        "paper_n_sample": stable_25().len(),
        "uniform_density": 1.0 / TWO_PI,
        "paper_samples": samples,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paper_samples_through_the_simple_method() {
        let s = paper_samples();
        let get = |k: &str, f: &str| s[k][f].as_f64().unwrap();
        assert_eq!(s["bb21"]["n"], 11);
        assert_eq!(s["sct25"]["n"], 21);
        // R and the mean direction do not depend on the Monte Carlo draw.
        assert!((get("bb21", "simple_r") - 0.6602).abs() < 1e-4);
        assert!((get("sct25", "simple_r") - 0.5198).abs() < 1e-4);
        assert!((get("bb21", "simple_mu_deg") - 57.29).abs() < 0.01);
        assert!((get("sct25", "simple_mu_deg") - 66.84).abs() < 0.01);
        // Monte Carlo significance, 400 000 trials at a fixed seed.
        assert!((get("bb21", "simple_sigma") - 2.545).abs() < 0.01);
        assert!((get("sct25", "simple_sigma") - 2.795).abs() < 0.01);
    }

    #[test]
    fn graded_key_is_the_sct25_simple_sigma() {
        let e = export();
        assert_eq!(
            e["simple_sigma_sct25"],
            e["paper_samples"]["sct25"]["simple_sigma"]
        );
        assert_eq!(e["published_simple_sigma_sct25"], 2.8);
        assert_eq!(
            e["simple_sigma_bb21"],
            e["paper_samples"]["bb21"]["simple_sigma"]
        );
    }
}
