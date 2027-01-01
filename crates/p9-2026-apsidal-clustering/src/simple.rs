//! The paper's "simple method" (Sect. 6, Eqs. 26-27; the "Simple" row of
//! Table 1).
//!
//! Sect. 6: "we compute s̄ = (1/N) Σ sin ϖi, c̄ = (1/N) Σ cos ϖi, and define
//! the clustering angle and magnitude as µ̂ = atan2(s̄, c̄), R = √(s̄² + c̄²)
//! ... For each random trial, we draw a number of random angles equal to the
//! number of actual objects in the sample from a uniform distribution
//! between 0 and 2π and compute the length of the mean resultant vector,
//! R_MC. The p-value is then simply the fraction of random trials for which
//! R_MC > R. We then convert the Monte Carlo p-value to a one-sided Gaussian
//! significance by inverting the standard normal cumulative distribution
//! function."
//!
//! Unlike the conditional-likelihood methods of Sects. 2-3, this needs only
//! the ϖ values, so it can be run on the paper's own samples where those are
//! identifiable (see [`crate::samples::sct25_varpi`]).

use p9_core::analysis::circular::{circular_mean, mean_resultant_length};
use p9_core::analysis::stats::p_value_to_sigma;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

/// Result of the simple method on one sample.
#[derive(Debug, Clone, Copy)]
pub struct SimpleResult {
    pub n: usize,
    /// Circular mean direction µ̂ (rad).
    pub mu: f64,
    /// Mean resultant length R.
    pub r: f64,
    /// Circular standard deviation sqrt(−2 ln R) (rad), Eq. (28).
    pub sigma_circ: f64,
    /// Monte Carlo p-value: fraction of uniform trials with R_MC > R.
    pub p: f64,
    /// One-sided Gaussian significance −Φ⁻¹(p).
    pub sigma: f64,
}

/// Run the simple method on `varpi` (radians) with `trials` uniform draws
/// from a seeded generator.
pub fn simple_method(varpi: &[f64], trials: usize, seed: u64) -> SimpleResult {
    let n = varpi.len();
    assert!(n > 0 && trials > 0);
    let r = mean_resultant_length(varpi);
    let mut rng = StdRng::seed_from_u64(seed);
    let mut draws = vec![0.0; n];
    let mut exceed = 0usize;
    for _ in 0..trials {
        for d in draws.iter_mut() {
            *d = rng.gen_range(0.0..std::f64::consts::TAU);
        }
        if mean_resultant_length(&draws) > r {
            exceed += 1;
        }
    }
    let p = exceed as f64 / trials as f64;
    SimpleResult {
        n,
        mu: circular_mean(varpi).expect("non-empty sample"),
        r,
        sigma_circ: (-2.0 * r.ln()).sqrt(),
        p,
        sigma: p_value_to_sigma(p),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_spacing_is_not_significant_and_a_tight_clump_is() {
        // Nearly even spacing: R ≈ 0.02, far below what 12 random angles give.
        let spread: Vec<f64> = (0..12)
            .map(|k| k as f64 * std::f64::consts::TAU / 12.0 + if k == 0 { 0.5 } else { 0.0 })
            .collect();
        let s = simple_method(&spread, 20_000, 1);
        assert!(s.r < 0.05);
        assert!(s.p > 0.95);
        let clump: Vec<f64> = (0..12).map(|k| 1.0 + 0.05 * k as f64).collect();
        let c = simple_method(&clump, 20_000, 1);
        assert_eq!(c.p, 0.0);
    }
}
