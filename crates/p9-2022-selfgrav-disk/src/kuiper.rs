//! The clustering statistic of §3.3: λ = (D⁺ − D⁻)√n, the Kuiper V statistic
//! scaled by √n (D⁺ and D⁻ are the largest and smallest signed differences
//! between the sample and uniform CDFs, so D⁺ − D⁻ = V), and its asymptotic
//! null distribution
//!
//! ```text
//!   P(λ' > λ) = 2 Σ_{j≥1} (4 j² λ² − 1) exp(−2 j² λ²).
//! ```
//!
//! The paper reads its rejection thresholds off this asymptotic law; the
//! finite-n check at the n = 18 of the observed sample is a seeded Monte
//! Carlo of uniform angles through `p9_core::analysis::circular::kuiper_statistic`.

use p9_core::analysis::circular::kuiper_statistic;
use p9_core::constants::TWO_PI;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

/// λ = V √n for a set of angles (radians).
pub fn lambda_statistic(angles: &[f64]) -> f64 {
    kuiper_statistic(angles) * (angles.len() as f64).sqrt()
}

/// Asymptotic upper tail P(λ' > λ) under uniformity.
pub fn asymptotic_tail(lambda: f64) -> f64 {
    if lambda < 0.4 {
        return 1.0;
    }
    let mut sum = 0.0;
    for j in 1..=100 {
        let j2l2 = (j * j) as f64 * lambda * lambda;
        let term = (4.0 * j2l2 - 1.0) * (-2.0 * j2l2).exp();
        sum += term;
        if term.abs() < 1e-16 {
            break;
        }
    }
    (2.0 * sum).clamp(0.0, 1.0)
}

/// λ at which uniformity is rejected with probability `p` (asymptotic):
/// the root of P(λ' > λ) = 1 − p, by bisection.
pub fn critical_lambda(p: f64) -> f64 {
    let (mut lo, mut hi) = (0.5, 5.0);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if asymptotic_tail(mid) > 1.0 - p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Monte Carlo P(λ' ≥ λ) for `n` uniform angles, `trials` draws, seeded.
pub fn finite_n_tail(lambda: f64, n: usize, trials: usize, seed: u64) -> f64 {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut angles = vec![0.0; n];
    let mut hits = 0usize;
    for _ in 0..trials {
        for a in angles.iter_mut() {
            *a = rng.gen::<f64>() * TWO_PI;
        }
        if lambda_statistic(&angles) >= lambda {
            hits += 1;
        }
    }
    hits as f64 / trials as f64
}
