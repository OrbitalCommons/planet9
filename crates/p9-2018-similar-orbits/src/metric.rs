//! The triplet distance metric (Eqs. 1 and 2) and the Section 3.2 comparison
//! against the de la Fuente Marcos et al. (2017) uniform control population.

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rand_distr::{Distribution, Normal};

use crate::elements::TRIPLET;

/// (a, e, i) of one object; i in degrees (the metric is scale-free in i).
pub type Aei = [f64; 3];

/// Section 3.2: 1137 of 125,000 dlFM control triplets (0.9096%) are more
/// similar than the observed triplet under Eq. (1).
pub const PUBLISHED_DLFM_FULL_FRACTION: f64 = 0.009096;
/// Section 3.2: MPC Set 1, 4023 of 125,000 (3.2%). Needs the MPC file of
/// 9 June 2018; quoted only, not reproduced.
pub const PUBLISHED_MPC_SET1_FULL_FRACTION: f64 = 0.032;
/// Section 3.2: MPC Set 2, 96 of 125,000 (0.077%). Quoted only.
pub const PUBLISHED_MPC_SET2_FULL_FRACTION: f64 = 0.00077;
/// Section 3.2 / Figure 9: under Eq. (2) (a only), "0.01% of trials in the
/// dlFM set are more similar".
pub const PUBLISHED_DLFM_A_ONLY_FRACTION: f64 = 0.0001;
/// Section 3.2: Set 1 under Eq. (2), 0.08%. Quoted only.
pub const PUBLISHED_MPC_SET1_A_ONLY_FRACTION: f64 = 0.0008;
/// Section 3.2: number of clone combinations and of control triplets.
pub const PAPER_TRIALS: usize = 125_000;

/// Which terms of the metric to use.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Metric {
    /// Eq. (1): a, e and i.
    Full,
    /// Eq. (2): a only.
    SemiMajorAxisOnly,
}

/// Eq. (1) / (2) at the current epoch (t = 0, so the normalising "initial"
/// elements are the elements themselves). The sum runs over ordered pairs
/// j ≠ k exactly as written, i.e. twice the sum over unordered pairs; the
/// factor cancels in every comparison made here. No square root: the paper's
/// equation sums the squared scaled differences.
pub fn triplet_distance(objs: &[Aei; 3], metric: Metric) -> f64 {
    let terms = match metric {
        Metric::Full => 3,
        Metric::SemiMajorAxisOnly => 1,
    };
    let mut d = 0.0;
    for j in 0..3 {
        for k in 0..3 {
            if j == k {
                continue;
            }
            for t in 0..terms {
                let x = (objs[j][t] - objs[k][t]) / (0.5 * (objs[j][t] + objs[k][t]));
                d += x * x;
            }
        }
    }
    d
}

/// Best-fit (a, e, i) of the triplet from Table 1.
pub fn triplet_best_fit() -> [Aei; 3] {
    TRIPLET.map(|o| [o.a, o.e, o.i_deg])
}

/// "Current average distance" of the triplet: the mean of the metric over
/// `n` combinations of clones, each drawn independently from a Gaussian with
/// the Table 1 1σ uncertainties (the paper draws from the fit covariance
/// matrices, which are not published).
pub fn triplet_mean_distance(n: usize, metric: Metric, seed: u64) -> f64 {
    let mut rng = StdRng::seed_from_u64(seed);
    let dists: Vec<[Normal<f64>; 3]> = TRIPLET
        .iter()
        .map(|o| {
            [
                Normal::new(o.a, o.sigma_a).unwrap(),
                Normal::new(o.e, o.sigma_e).unwrap(),
                Normal::new(o.i_deg, o.sigma_i_deg).unwrap(),
            ]
        })
        .collect();
    let mut sum = 0.0;
    for _ in 0..n {
        let clones = [0, 1, 2].map(|j| dists[j].map(|d| d.sample(&mut rng)));
        sum += triplet_distance(&clones, metric);
    }
    sum / n as f64
}

/// One draw from the de la Fuente Marcos et al. (2017) uniform test-particle
/// population as described in Section 3.2: a ∈ (150, 800) AU,
/// e ∈ (0.7, 0.95), i ∈ (0, 55)°, uniform in each, kept only if
/// q = a(1 − e) ∈ (30, 90) AU (rejection sampling).
pub fn sample_dlfm<R: Rng>(rng: &mut R) -> Aei {
    loop {
        let a = rng.gen_range(150.0..800.0);
        let e = rng.gen_range(0.7..0.95);
        let q = a * (1.0 - e);
        if q > 30.0 && q < 90.0 {
            return [a, e, rng.gen_range(0.0..55.0)];
        }
    }
}

/// Fraction of `n` random dlFM triplets whose metric distance is below
/// `threshold`.
pub fn dlfm_fraction_below(threshold: f64, n: usize, metric: Metric, seed: u64) -> f64 {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut hits = 0usize;
    for _ in 0..n {
        let t = [
            sample_dlfm(&mut rng),
            sample_dlfm(&mut rng),
            sample_dlfm(&mut rng),
        ];
        if triplet_distance(&t, metric) < threshold {
            hits += 1;
        }
    }
    hits as f64 / n as f64
}
