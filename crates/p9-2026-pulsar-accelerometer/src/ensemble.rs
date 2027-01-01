//! Source-level Eq.1–6 Monte Carlo for all three Galactic potentials.
//! Unlike the old Table-I diagonal approximation, the reconstructed vector's
//! covariance is fully populated and directional widths are empirical tails.
//! McMillan draws are shared across sources, retaining their residual covariance.
use nalgebra::{DMatrix, Matrix3, Vector3};
use p9_core::analysis::thermal::C_LIGHT;
use p9_core::constants::{AU_M, DAY_S, PC_AU, YEAR_DAYS};
use rand::{rngs::StdRng, Rng, SeedableRng};
use rand_distr::{Distribution, StandardNormal};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Deserialize)]
pub struct Source {
    pub name: String,
    pub direction: [f64; 3],
    pub parallax: [f64; 2],
    pub pm: [f64; 2],
    pub period: [f64; 2],
    pub pdot: [f64; 2],
    pub gr: [f64; 2],
}
#[derive(Deserialize)]
pub struct Model {
    pub name: String,
    pub galactic: Vec<Vec<f64>>,
}
#[derive(Deserialize)]
pub struct Posterior {
    pub name: String,
    #[serde(skip)]
    pub mean: Vec<Vec<f64>>,
    #[serde(skip)]
    pub basis: Vec<Vec<Vec<f64>>>,
    pub rank: usize,
    pub sources: usize,
    pub grid_points: usize,
    pub posterior_draws: usize,
    /// One row per posterior draw, in the order of `data/mcmillan-draws.csv`.
    #[serde(skip)]
    pub coefficients: Vec<Vec<f64>>,
    pub max_compression_error: f64,
}
pub struct Inputs {
    pub sources: Vec<Source>,
    pub distances_kpc: Vec<f64>,
    pub models: Vec<Model>,
    pub posterior: Posterior,
}
pub fn inputs() -> Inputs {
    #[derive(Deserialize)]
    struct FixedInputs {
        sources: Vec<Source>,
        distances_kpc: Vec<f64>,
        models: Vec<Model>,
    }
    let fixed: FixedInputs =
        serde_json::from_str(include_str!("../data/inputs.json")).expect("sourced timing inputs");
    let mut posterior: Posterior =
        serde_json::from_str(include_str!("../data/mcmillan-fields.json"))
            .expect("posterior metadata");
    assert_eq!(posterior.sources, fixed.sources.len());
    assert_eq!(posterior.grid_points, fixed.distances_kpc.len());
    let bytes = include_bytes!("../data/mcmillan-fields.f32");
    assert_eq!(
        bytes.len(),
        (posterior.rank + 1) * posterior.sources * posterior.grid_points * 4
    );
    let values: Vec<f64> = bytes
        .chunks_exact(4)
        .map(|b| f32::from_le_bytes(b.try_into().unwrap()) as f64)
        .collect();
    let mut fields = values
        .chunks_exact(posterior.sources * posterior.grid_points)
        .map(|f| {
            f.chunks_exact(posterior.grid_points)
                .map(|s| s.to_vec())
                .collect()
        });
    posterior.mean = fields.next().unwrap();
    posterior.basis = fields.collect();
    let bytes = include_bytes!("../data/mcmillan-coefficients.f64");
    assert_eq!(bytes.len(), posterior.posterior_draws * posterior.rank * 8);
    posterior.coefficients = bytes
        .chunks_exact(posterior.rank * 8)
        .map(|row| {
            row.chunks_exact(8)
                .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
                .collect()
        })
        .collect();
    Inputs {
        sources: fixed.sources,
        distances_kpc: fixed.distances_kpc,
        models: fixed.models,
        posterior,
    }
}
/// GLS for arbitrary source covariance, including shared potential draws.
/// A caller must supply measured/propagated covariance, never inferred
/// correlations chosen to fit a desired sky limit.
pub fn joint_projection(directions: &[[f64; 3]], covariance: DMatrix<f64>) -> Option<DMatrix<f64>> {
    let h = DMatrix::from_fn(directions.len(), 3, |i, j| -directions[i][j]);
    let w = covariance.try_inverse()?;
    let normal = h.transpose() * &w * &h;
    Some(normal.try_inverse()? * h.transpose() * w)
}
fn draw(rng: &mut StdRng, value: [f64; 2]) -> f64 {
    let z: f64 = StandardNormal.sample(rng);
    value[0] + value[1] * z
}
/// Same positive-parallax draw enters both timing and Galactic contributions.
pub fn timing_draw(source: &Source, rng: &mut StdRng) -> (f64, f64) {
    let parallax = loop {
        let p = draw(rng, source.parallax);
        if p > 0.0 {
            break p;
        }
    };
    let distance = 1.0 / parallax;
    let pm = draw(rng, source.pm) / (PC_AU * 1e3) / (YEAR_DAYS * DAY_S);
    let pb = draw(rng, source.period) * DAY_S;
    let angular = YEAR_DAYS * DAY_S * PC_AU * 1e6;
    let rate = (draw(rng, source.pdot) - draw(rng, source.gr)) / pb
        - pm * pm * distance * 1000.0 * PC_AU * AU_M / C_LIGHT;
    (rate * angular, distance)
}
fn grid_location(distance: f64, grid: &[f64]) -> (usize, f64) {
    assert!(
        distance >= grid[0] && distance <= grid[grid.len() - 1],
        "distance outside force grid, extend it instead of clipping draws"
    );
    let x = (distance.ln() - grid[0].ln()) / (grid[1] / grid[0]).ln();
    let i = (x.floor() as usize).min(grid.len() - 2);
    (i, x - i as f64)
}
fn interpolate((i, t): (usize, f64), values: &[f64]) -> f64 {
    values[i] + (values[i + 1] - values[i]) * t
}
pub struct Fit {
    pub name: String,
    pub samples: Vec<Vector3<f64>>,
    pub mean: Vector3<f64>,
    pub covariance: Matrix3<f64>,
    pub normal: Matrix3<f64>,
    pub source_mean: Vec<f64>,
    pub source_variance: Vec<f64>,
    pub source_covariance: DMatrix<f64>,
}
pub fn fit(input: &Inputs, model_index: usize, draws: usize, seed: u64) -> Fit {
    assert!(draws > 3);
    let shared = model_index == input.models.len();
    let mut potential_rng = StdRng::seed_from_u64(seed ^ 0x9e3779b97f4a7c15);
    let potential_ids: Vec<usize> = (0..draws)
        .map(|_| potential_rng.gen_range(0..input.posterior.coefficients.len()))
        .collect();
    let residuals: Vec<Vec<f64>> = input
        .sources
        .par_iter()
        .enumerate()
        .map(|(i, s)| {
            // Identical per-source streams across Galactic models preserve paired draws.
            let mut rng = StdRng::seed_from_u64(seed.wrapping_add(i as u64 * 104729));
            (0..draws)
                .map(|k| {
                    let (tim, d) = timing_draw(s, &mut rng);
                    let location = grid_location(d, &input.distances_kpc);
                    let galactic = if shared {
                        let posterior = &input.posterior;
                        let mut a = interpolate(location, &posterior.mean[i]);
                        for (basis, coefficient) in posterior
                            .basis
                            .iter()
                            .zip(&posterior.coefficients[potential_ids[k]])
                        {
                            a += coefficient * interpolate(location, &basis[i]);
                        }
                        a
                    } else {
                        interpolate(location, &input.models[model_index].galactic[i])
                    };
                    tim - galactic
                })
                .collect()
        })
        .collect();
    let means: Vec<f64> = residuals
        .iter()
        .map(|r| r.iter().sum::<f64>() / draws as f64)
        .collect();
    let source_covariance = DMatrix::from_fn(input.sources.len(), input.sources.len(), |i, j| {
        if !shared && i != j {
            return 0.0;
        }
        residuals[i]
            .iter()
            .zip(&residuals[j])
            .map(|(a, b)| (a - means[i]) * (b - means[j]))
            .sum::<f64>()
            / (draws - 1) as f64
    });
    let variances = source_covariance.diagonal().iter().copied().collect();
    let directions: Vec<_> = input.sources.iter().map(|s| s.direction).collect();
    let h = DMatrix::from_fn(directions.len(), 3, |i, j| -directions[i][j]);
    let w = source_covariance
        .clone()
        .try_inverse()
        .expect("positive source covariance");
    let f = h.transpose() * w * h;
    let normal = Matrix3::from_fn(|i, j| f[(i, j)]);
    let projection =
        joint_projection(&directions, source_covariance.clone()).expect("full sky rank");
    let mut samples = vec![Vector3::zeros(); draws];
    for (i, values) in residuals.iter().enumerate() {
        let coefficient = Vector3::new(projection[(0, i)], projection[(1, i)], projection[(2, i)]);
        for (g, r) in samples.iter_mut().zip(values) {
            *g += coefficient * *r;
        }
    }
    let mean = samples.iter().sum::<Vector3<f64>>() / draws as f64;
    let covariance = samples.iter().fold(Matrix3::zeros(), |acc, g| {
        let d = g - mean;
        acc + d * d.transpose()
    }) / (draws - 1) as f64;
    Fit {
        name: if shared {
            input.posterior.name.clone()
        } else {
            input.models[model_index].name.clone()
        },
        samples,
        mean,
        covariance,
        normal,
        source_mean: means,
        source_variance: variances,
        source_covariance,
    }
}
pub fn empirical_limit(fit: &Fit, direction: Vector3<f64>) -> f64 {
    let w = fit.normal * direction / direction.dot(&(fit.normal * direction));
    let mean = w.dot(&fit.mean);
    let mut centered: Vec<f64> = fit.samples.iter().map(|g| w.dot(&(g - fit.mean))).collect();
    let index = (0.05 * (centered.len() - 1) as f64).floor() as usize;
    let (_, q, _) = centered.select_nth_unstable_by(index, f64::total_cmp);
    mean.max(0.0) - *q
}
#[derive(Serialize, Deserialize, Debug)]
pub struct ModelReport {
    pub name: String,
    pub mean: [f64; 3],
    pub covariance: [[f64; 3]; 3],
    pub correlation: [[f64; 3]; 3],
    pub sky_quantiles: [f64; 3],
    pub source_mean: Vec<f64>,
    pub source_variance: Vec<f64>,
    pub source_covariance: Vec<Vec<f64>>,
}
#[derive(Serialize, Deserialize, Debug)]
pub struct Report {
    pub draws: usize,
    pub sky_points: usize,
    pub seed: u64,
    pub models: Vec<ModelReport>,
    pub conservative_envelope: [f64; 3],
    pub observer_only_reaches_pc: [f64; 3],
    pub posterior_draws: usize,
    pub field_compression_error: f64,
}
fn quantiles(mut x: Vec<f64>) -> [f64; 3] {
    x.sort_by(f64::total_cmp);
    [x[x.len() / 2], x[3 * x.len() / 4], x[x.len() - 1]]
}
pub fn run(draws: usize, sky_points: usize, seed: u64) -> Report {
    run_with_inputs(&inputs(), draws, sky_points, seed)
}
pub fn run_with_inputs(input: &Inputs, draws: usize, sky_points: usize, seed: u64) -> Report {
    use crate::local_mass_reach_pc;
    assert!(sky_points >= 4);
    let fits: Vec<Fit> = (0..=input.models.len())
        .map(|m| fit(input, m, draws, seed))
        .collect();
    let limits: Vec<Vec<f64>> = (0..sky_points)
        .into_par_iter()
        .map(|i| {
            let z = 1.0 - 2.0 * (i as f64 + 0.5) / sky_points as f64;
            let p = i as f64 * PI * (3.0 - 5_f64.sqrt());
            let n = Vector3::new(
                (1.0 - z * z).sqrt() * p.cos(),
                (1.0 - z * z).sqrt() * p.sin(),
                z,
            );
            fits.iter().map(|f| empirical_limit(f, n)).collect()
        })
        .collect();
    let envelope = quantiles(
        limits
            .iter()
            .map(|l| l.iter().copied().fold(0.0, f64::max))
            .collect(),
    );
    let models = fits
        .iter()
        .enumerate()
        .map(|(i, f)| ModelReport {
            name: f.name.clone(),
            mean: f.mean.into(),
            covariance: std::array::from_fn(|j| std::array::from_fn(|k| f.covariance[(j, k)])),
            correlation: std::array::from_fn(|j| {
                std::array::from_fn(|k| {
                    f.covariance[(j, k)] / (f.covariance[(j, j)] * f.covariance[(k, k)]).sqrt()
                })
            }),
            sky_quantiles: quantiles(limits.iter().map(|l| l[i]).collect()),
            source_mean: f.source_mean.clone(),
            source_variance: f.source_variance.clone(),
            source_covariance: (0..f.source_covariance.nrows())
                .map(|j| {
                    (0..f.source_covariance.ncols())
                        .map(|k| f.source_covariance[(j, k)])
                        .collect()
                })
                .collect(),
        })
        .collect();
    Report {
        draws,
        sky_points,
        seed,
        models,
        conservative_envelope: envelope,
        observer_only_reaches_pc: envelope.map(|a| local_mass_reach_pc(10.0, a)),
        posterior_draws: input.posterior.coefficients.len(),
        field_compression_error: input.posterior.max_compression_error,
    }
}
