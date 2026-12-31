//! Clustering significance of Brown & Batygin (2021), Section 3.
//!
//! The paper's test: 10^6 iterations, each drawing (i, varpi, Omega) for
//! the 11 sample objects from their individual detection biases B_j
//! ([`crate::bias`]) under uniform varpi and Omega and an inclination
//! distribution sin i exp(-i^2 / 2 sigma^2) with sigma = 16 deg; each draw is
//! projected to the canonical Poincare variables (x, y, p, q) of BB19 and
//! the 11 are averaged. The real sample's average is "more extreme than
//! 99.6% of the simulated data" (0.4% chance).
//!
//! "More extreme" is read two ways, both reported:
//!
//! - [`Bb21Significance::p_distance`]: the fraction of iterations whose 4-D
//!   average lies farther from the origin than the real one (BB21's words:
//!   "note whether or not this average position is more distant than the
//!   average position of the real sample");
//! - [`Bb21Significance::p_mahalanobis`]: the fraction lying outside the
//!   covariance ellipsoid of the simulated averages that passes through the
//!   real one (the four-dimensional analogue of BB19's ellipse fit).
//!
//! The Rayleigh test on varpi alone is kept as a labelled textbook baseline.

use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use nalgebra::{Matrix4, Vector4};
use p9_2019_clustering::poincare_variables::{mean_state, PoincareState};
use p9_core::analysis::circular::{circular_mean, mean_resultant_length, rayleigh_p_value};
use p9_core::constants::{DEG2RAD, TWO_PI};
use p9_core::data::etno::Etno;
use p9_core::types::OrbitalElements;
use p9_core::units::{radians, Angle};

use crate::bias::{bin_centre, inclination_prior_weight, BiasMap, BIN_DEG, N_ANG, N_I};

/// Width of the paper's significance-test inclination distribution (deg).
pub const BB21_SIGMA_I_DEG: f64 = 16.0;
/// Iterations of the paper's significance test.
pub const BB21_ITERATIONS: usize = 1_000_000;
/// The paper's result: the real sample is more extreme than 99.6% of draws.
pub const BB21_PUBLISHED_CONFIDENCE: f64 = 0.996;
/// Histogram of the simulated averages' distance from the origin:
/// `DISTANCE_BINS` bins over [0, `DISTANCE_MAX`] (the last bin also holds
/// anything beyond).
pub const DISTANCE_BINS: usize = 40;
pub const DISTANCE_MAX: f64 = 0.8;

/// Result of the analytic Rayleigh test.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ClusteringConfidence {
    /// Rayleigh test statistic Z = n * R^2
    pub rayleigh_z: f64,
    /// Mean resultant length R (0 = uniform, 1 = perfectly aligned)
    pub mean_resultant_length: f64,
    /// Mean direction of clustering (radians)
    pub mean_direction: f64,
    /// p-value from the Rayleigh test
    pub p_value: f64,
    /// Confidence level (1 - p_value)
    pub confidence: f64,
    /// Number of objects analyzed
    pub n_objects: usize,
}

impl ClusteringConfidence {
    /// Mean direction of clustering as a dimension-checked [`Angle`].
    pub fn mean_direction_angle(&self) -> Angle {
        radians(self.mean_direction)
    }
}

/// Analytic, small-n-corrected Rayleigh test on varpi values (uniform null,
/// no bias): a baseline, not the paper's test.
pub fn compute_clustering_significance(varpi_values: &[f64]) -> ClusteringConfidence {
    let n = varpi_values.len();
    assert!(n > 0, "Need at least one varpi value");

    let r = mean_resultant_length(varpi_values);
    let z = n as f64 * r * r;
    let mean_direction = circular_mean(varpi_values)
        .map(|m| m.rem_euclid(TWO_PI))
        .unwrap_or(0.0);
    let p_value = rayleigh_p_value(varpi_values);

    ClusteringConfidence {
        rayleigh_z: z,
        mean_resultant_length: r,
        mean_direction,
        p_value,
        confidence: 1.0 - p_value,
        n_objects: n,
    }
}

/// Draws (i, varpi, Omega) from one object's bias times the inclination
/// prior: a cumulative table over the map's cells, uniform within a cell.
#[derive(Debug, Clone)]
pub struct BiasSampler {
    cdf: Vec<f64>,
}

impl BiasSampler {
    pub fn new(map: &BiasMap, sigma_i: f64) -> Self {
        let mut acc = 0.0;
        let mut cdf = Vec::with_capacity(map.cells.len());
        for ii in 0..N_I {
            let w = inclination_prior_weight(bin_centre(ii), sigma_i);
            let base = ii * N_ANG * N_ANG;
            for &c in &map.cells[base..base + N_ANG * N_ANG] {
                acc += w * c as f64;
                cdf.push(acc);
            }
        }
        assert!(acc > 0.0, "bias map of {} is empty", map.name);
        Self { cdf }
    }

    /// One draw (i, varpi, Omega), radians.
    pub fn draw<R: Rng>(&self, rng: &mut R) -> (f64, f64, f64) {
        let total = *self.cdf.last().expect("non-empty");
        let u = rng.gen::<f64>() * total;
        let idx = self
            .cdf
            .partition_point(|&c| c <= u)
            .min(self.cdf.len() - 1);
        let io = idx % N_ANG;
        let iw = (idx / N_ANG) % N_ANG;
        let ii = idx / (N_ANG * N_ANG);
        let bin = BIN_DEG * DEG2RAD;
        let jitter = |k: usize, rng: &mut R| (k as f64 + rng.gen::<f64>()) * bin;
        (jitter(ii, rng), jitter(iw, rng), jitter(io, rng))
    }
}

/// Poincare (x, y, p, q) of an object with eccentricity `e` and angles
/// (radians).
fn poincare(e: f64, i: f64, varpi: f64, omega_big: f64) -> PoincareState {
    PoincareState::from_elements(&OrbitalElements {
        a: 1.0,
        e,
        i,
        omega: varpi - omega_big,
        omega_big,
        mean_anomaly: 0.0,
    })
}

fn to_vec(s: &PoincareState) -> Vector4<f64> {
    Vector4::new(s.x, s.y, s.p, s.q_var)
}

/// Result of the BB21 bias-aware 4-D clustering test.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Bb21Significance {
    pub n_objects: usize,
    pub n_iterations: usize,
    pub sigma_i_deg: f64,
    /// Real sample's average (x, y, p, q).
    pub observed_mean: [f64; 4],
    /// Centroid of the simulated averages (where the bias alone pushes the
    /// average).
    pub random_centroid: [f64; 4],
    /// Fraction of simulated averages farther from the origin than the
    /// real one (BB21's wording).
    pub p_distance: f64,
    /// Fraction outside the covariance ellipsoid through the real average.
    pub p_mahalanobis: f64,
    /// Fraction farther from the centroid of the simulated averages than
    /// the real one (Euclidean).
    pub p_centroid: f64,
    /// Counts of simulated averages by distance from the origin.
    pub null_distance_counts: Vec<usize>,
}

impl Bb21Significance {
    /// 1 - p_distance, the number the paper prints as 99.6%.
    pub fn confidence(&self) -> f64 {
        1.0 - self.p_distance
    }

    /// Distance of the real average from the origin.
    pub fn observed_distance(&self) -> f64 {
        self.observed_mean.iter().map(|v| v * v).sum::<f64>().sqrt()
    }
}

/// The BB21 significance test for `sample` with its bias `maps` (same
/// order), `n_iterations` draws, inclination width `sigma_i` (radians).
/// Deterministic for a given seed and iteration count (fixed 10,000-draw
/// chunks, each seeded from `seed`).
pub fn bb21_clustering_significance(
    sample: &[Etno],
    maps: &[BiasMap],
    sigma_i: f64,
    n_iterations: usize,
    seed: u64,
) -> Bb21Significance {
    assert_eq!(sample.len(), maps.len());
    let samplers: Vec<BiasSampler> = maps.iter().map(|m| BiasSampler::new(m, sigma_i)).collect();
    let observed: Vec<PoincareState> = sample
        .iter()
        .map(|o| PoincareState::from_elements(&o.elements()))
        .collect();
    let obs = to_vec(&mean_state(&observed));

    const CHUNK: usize = 10_000;
    let n_chunks = n_iterations.div_ceil(CHUNK);
    let means: Vec<Vector4<f64>> = (0..n_chunks)
        .into_par_iter()
        .flat_map_iter(|c| {
            let mut rng = rand::rngs::StdRng::seed_from_u64(seed.wrapping_add(c as u64));
            let n = CHUNK.min(n_iterations - c * CHUNK);
            let mut states = vec![observed[0]; sample.len()];
            (0..n)
                .map(|_| {
                    for ((s, o), smp) in states.iter_mut().zip(sample).zip(&samplers) {
                        let (i, varpi, omega_big) = smp.draw(&mut rng);
                        *s = poincare(o.e, i, varpi, omega_big);
                    }
                    to_vec(&mean_state(&states))
                })
                .collect::<Vec<_>>()
        })
        .collect();

    let n = means.len() as f64;
    let centroid = means.iter().fold(Vector4::zeros(), |acc, m| acc + m) / n;
    let cov = means.iter().fold(Matrix4::zeros(), |acc, m| {
        let d = m - centroid;
        acc + d * d.transpose()
    }) / (n - 1.0);
    let inv = cov
        .try_inverse()
        .expect("covariance of simulated averages is singular");
    let maha = |v: &Vector4<f64>| {
        let d = v - centroid;
        (d.transpose() * inv * d)[(0, 0)]
    };
    let obs_norm = obs.norm();
    let obs_maha = maha(&obs);
    let far = means.iter().filter(|m| m.norm() >= obs_norm).count();
    let outside = means.iter().filter(|m| maha(m) >= obs_maha).count();
    let obs_off = (obs - centroid).norm();
    let off = means
        .iter()
        .filter(|m| (*m - centroid).norm() >= obs_off)
        .count();

    Bb21Significance {
        n_objects: sample.len(),
        n_iterations,
        sigma_i_deg: sigma_i / DEG2RAD,
        observed_mean: [obs[0], obs[1], obs[2], obs[3]],
        random_centroid: [centroid[0], centroid[1], centroid[2], centroid[3]],
        p_distance: far as f64 / n,
        p_mahalanobis: outside as f64 / n,
        p_centroid: off as f64 / n,
        null_distance_counts: {
            let mut counts = vec![0usize; DISTANCE_BINS];
            for m in &means {
                let k = (m.norm() / DISTANCE_MAX * DISTANCE_BINS as f64) as usize;
                counts[k.min(DISTANCE_BINS - 1)] += 1;
            }
            counts
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use uom::si::angle::radian;

    #[test]
    fn typed_mean_direction_matches_f64() {
        let result = compute_clustering_significance(&[0.7, 0.8, 0.9, 1.0]);
        assert_relative_eq!(
            result.mean_direction_angle().get::<radian>(),
            result.mean_direction,
            epsilon = 1e-12
        );
    }

    #[test]
    fn test_perfectly_clustered() {
        let angles = vec![1.0, 1.0, 1.0, 1.0, 1.0];
        let result = compute_clustering_significance(&angles);
        assert_relative_eq!(result.mean_resultant_length, 1.0, epsilon = 1e-10);
        assert!(result.p_value < 0.01);
        assert!(result.confidence > 0.99);
    }

    /// An isotropic bias map gives back the null: draws uniform in varpi and
    /// Omega, inclinations from the prior.
    #[test]
    fn isotropic_map_sampler_is_uniform_in_varpi() {
        // Isotropic poles: cell weight proportional to sin i.
        let cells = (0..N_I * N_ANG * N_ANG)
            .map(|k| bin_centre(k / (N_ANG * N_ANG)).sin() as f32)
            .collect();
        let map = BiasMap::new("isotropic", cells);
        let s = BiasSampler::new(&map, BB21_SIGMA_I_DEG * DEG2RAD);
        let mut rng = rand::rngs::StdRng::seed_from_u64(3);
        let n = 40_000;
        let (mut cx, mut cy, mut mean_i) = (0.0, 0.0, 0.0);
        for _ in 0..n {
            let (i, w, _) = s.draw(&mut rng);
            cx += w.cos();
            cy += w.sin();
            mean_i += i;
        }
        let r = (cx * cx + cy * cy).sqrt() / n as f64;
        assert!(r < 0.02, "resultant {r}");
        // Mean of sin i exp(-i^2/2s^2) at s = 16 deg is s sqrt(pi/2) = 20 deg
        // (small-angle; 2 deg bins).
        let mean_deg = mean_i / n as f64 / DEG2RAD;
        assert!((mean_deg - 20.0).abs() < 1.0, "mean i = {mean_deg}");
    }
}
