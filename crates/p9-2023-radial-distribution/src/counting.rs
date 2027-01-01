//! Small-count diagnostics: exact central Poisson intervals, not fitted bands.
//!
//! Garwood intervals invert Poisson tails at alpha/2 on each side. Equal-rate
//! tests condition two equal-exposure Poisson counts on their sum, giving a
//! Binomial(n, 1/2) test. These diagnose counting noise, not integrator accuracy,
//! uncertainty in the stellar encounter, or dependence between tracers.

/// Named confidence level used for the paper's small population counts.
pub const CONFIDENCE: f64 = 0.95;
/// Nesvorny et al. (2023), Table 1, Cluster2 scattered disk: 0.34% of the disk.
pub const PUBLISHED_CLUSTER2_IMPLANTED: f64 = 0.0034;

fn poisson_cdf(k: usize, mean: f64) -> f64 {
    if mean == 0.0 {
        return 1.0;
    }
    let mut log_factorial = 0.0;
    let mut sum = 0.0;
    for j in 0..=k {
        if j > 0 {
            log_factorial += (j as f64).ln();
        }
        sum += ((j as f64) * mean.ln() - mean - log_factorial).exp();
    }
    sum.min(1.0)
}

fn inverse_mean(k: usize, probability: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, k as f64 + 1.0);
    while poisson_cdf(k, hi) > probability {
        hi *= 2.0;
    }
    for _ in 0..100 {
        let mid = (lo + hi) / 2.0;
        if poisson_cdf(k, mid) > probability {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

/// Exact central Garwood interval for a Poisson mean (count scale).
/// Equivalent to half the chi-square quantiles with 2k and 2(k+1) degrees
/// of freedom; the lower limit at zero observations is exactly zero.
pub fn poisson_mean_interval(count: usize, confidence: f64) -> [f64; 2] {
    assert!(confidence > 0.0 && confidence < 1.0);
    let tail = (1.0 - confidence) / 2.0;
    [
        if count == 0 {
            0.0
        } else {
            inverse_mean(count - 1, 1.0 - tail)
        },
        inverse_mean(count, tail),
    ]
}

/// Exact two-sided central test of equal rates for independent Poisson counts
/// with equal exposure. Sharing seeds/particles violates independence: use
/// this as a stated counting-scale diagnostic, not a calibrated ensemble p.
pub fn equal_rate_p(a: usize, b: usize) -> f64 {
    let n = a + b;
    let mut log_choose = 0.0;
    let mut lower = 0.0;
    for k in 0..=a.min(b) {
        if k > 0 {
            log_choose += ((n - k + 1) as f64).ln() - (k as f64).ln();
        }
        lower += (log_choose - (n as f64) * 2.0_f64.ln()).exp();
    }
    (2.0 * lower).min(1.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn garwood_matches_chi_square_quantiles() {
        // Independent chi-square quantile values, 95% two-sided intervals.
        for (k, expected) in [
            (0, [0.0, 3.6888794541139363]),
            (3, [0.6186721228956014, 8.767273069742323]),
            (7, [2.8143630515198654, 14.422675361702376]),
        ] {
            let actual = poisson_mean_interval(k, CONFIDENCE);
            for j in 0..2 {
                assert!((actual[j] - expected[j]).abs() < 1e-9);
            }
        }
    }
    #[test]
    fn old_and_new_implants_allow_published_rate_but_not_zero() {
        for k in [3, 7] {
            let [lo, hi] = poisson_mean_interval(k, CONFIDENCE);
            assert!(lo > 0.0);
            assert!((lo..=hi).contains(&(1200.0 * PUBLISHED_CLUSTER2_IMPLANTED)));
        }
        assert!((equal_rate_p(1, 6) - 0.125).abs() < 1e-12);
        assert!((equal_rate_p(3, 7) - 0.34375).abs() < 1e-12);
        assert_eq!(equal_rate_p(0, 0), 1.0);
    }
}
