//! The orbit posterior from the paper's published simulation outputs.
//!
//! Brown & Batygin (2021) Table 2 prints, for each of the 121 simulations,
//! (m9, a9, i9, e9), the (varpi9, Omega9) of maximum likelihood and the
//! log-likelihood there. Those likelihoods already contain the paper's
//! sample and its per-object bias (Section 4.3), and are published as data,
//! so Sections 4.4-4.5 can be rerun on them:
//!
//! - **Emulator.** A Gaussian process with the paper's kernel,
//!   C * Matern(nu = 1.5) + C, over its rescaled inputs
//!   (m9, a' = (a9/m9)^-1/2, i9, q' = (a9 (1 - e9)/m9)^-1/2), length scales
//!   confined to the paper's bounds (0.5, 2), (0.02, 0.05), (1, 10),
//!   (1, 100), in that order ([`ArdMatern32Gp`]).
//! - **Artificial points.** "Beyond the domain of the simulations we add
//!   artificial points with low likelihood"; how many and where is not
//!   printed. Here: a 6^4 lattice over the prior box, keeping the nodes
//!   farther than 0.35 (in units of each input's simulated range) from every
//!   simulation, each given the lowest published log-likelihood.
//! - **MCMC.** The paper's ensemble sampler, 100 walkers, priors uniform in
//!   m9 and Omega/varpi, sin i9 in inclination, e9 in eccentricity, and
//!   either uniform or the cluster-scattering Frechet prior in a9
//!   (alpha = 1.2, beta = 1570 AU, mu = -70 AU). The prior box is ours (the
//!   paper does not print one): m9 in [3, 20] (the simulated masses),
//!   a9 in [200, 1100] AU, i9 in [0, 60] deg, e9 in [0, 0.8].
//!
//! The angular likelihood maps are not published, only their maxima, so
//! (varpi9, Omega9) cannot be marginalised as the paper does. What is
//! computed instead is the published best orientation, emulated with the
//! same GP form and evaluated at the posterior samples: its median is
//! comparable to the paper's, its spread is a lower bound on the paper's.

use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use p9_core::constants::DEG2RAD;

use crate::gp::ArdMatern32Gp;
use crate::mcmc::{init_walkers_in_box, quantile, EnsembleSampler};

const TABLE2: &str = include_str!("../data/bb21_table2.txt");

/// The paper's length-scale bounds for (m9, a', i9, q').
pub const BB21_LENGTH_BOUNDS: [(f64, f64); 4] =
    [(0.5, 2.0), (0.02, 0.05), (1.0, 10.0), (1.0, 100.0)];

/// Prior box (m9 [Earth masses], a9 [AU], e9, i9 [deg]).
pub const PRIOR_BOX: [(f64, f64); 4] = [(3.0, 20.0), (200.0, 1100.0), (0.0, 0.8), (0.0, 60.0)];

/// Frechet cluster-scattering prior on a9 (Batygin & Brown 2021 via the
/// paper): alpha, beta (AU), mu (AU).
pub const CLUSTER_PRIOR: (f64, f64, f64) = (1.2, 1570.0, -70.0);

/// One row of Table 2.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Bb21Simulation {
    pub m9: f64,
    pub a9: f64,
    pub i9_deg: f64,
    pub e9: f64,
    pub varpi9_deg: f64,
    pub omega9_deg: f64,
    pub ln_likelihood: f64,
    pub delta_ln_likelihood: f64,
    pub n_particles: u32,
}

/// The 121 simulations of Table 2.
pub fn bb21_simulations() -> Vec<Bb21Simulation> {
    TABLE2
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            let f: Vec<f64> = l
                .split_whitespace()
                .map(|v| v.parse().expect("numeric Table 2 field"))
                .collect();
            assert_eq!(f.len(), 9, "malformed Table 2 row: {l}");
            Bb21Simulation {
                m9: f[0],
                a9: f[1],
                i9_deg: f[2],
                e9: f[3],
                varpi9_deg: f[4],
                omega9_deg: f[5],
                ln_likelihood: f[6],
                delta_ln_likelihood: f[7],
                n_particles: f[8] as u32,
            }
        })
        .collect()
}

/// How the fourth emulator input and its length-scale bound are read.
///
/// The paper replaces e9 by q' = (q9/m9)^-1/2 and gives the four bounds
/// (0.5, 2), (0.02, 0.05), (1, 10), (1, 100) "for units of earth masses,
/// AU, and degrees". Read literally ([`EmulatorForm::Paper`]) the fourth
/// bound puts a length scale of at least 1 on q', whose simulated range is
/// about 0.3, so the emulator cannot resolve e9 at all. Two readings that
/// make the bound meaningful are kept for comparison.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum EmulatorForm {
    /// q' with bound (1, 100), as printed.
    Paper,
    /// q9 in AU with bound (1, 100) AU.
    PerihelionAu,
    /// q' with the a' bound (0.02, 0.05).
    QPrimeShort,
}

impl EmulatorForm {
    /// Length-scale bounds for (m9, a', i9, fourth input).
    pub fn bounds(self) -> [(f64, f64); 4] {
        let mut b = BB21_LENGTH_BOUNDS;
        if self == EmulatorForm::QPrimeShort {
            b[3] = b[1];
        }
        b
    }
}

/// Emulator inputs for (m9, a9, i9 [deg], e9).
pub fn emulator_inputs(form: EmulatorForm, m9: f64, a9: f64, i9_deg: f64, e9: f64) -> [f64; 4] {
    let q9 = a9 * (1.0 - e9);
    let fourth = match form {
        EmulatorForm::PerihelionAu => q9,
        _ => (q9 / m9).powf(-0.5),
    };
    [m9, (a9 / m9).powf(-0.5), i9_deg, fourth]
}

/// Prior on a9.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SemiMajorAxisPrior {
    /// The paper's adopted prior.
    Uniform,
    /// The cluster-scattering Frechet prior.
    ClusterScattering,
}

/// Settings of the emulator + MCMC run.
#[derive(Debug, Clone, Copy)]
pub struct PosteriorConfig {
    pub prior: SemiMajorAxisPrior,
    pub emulator: EmulatorForm,
    pub artificial_points: bool,
    pub n_walkers: usize,
    pub n_steps: usize,
    pub burn_in: usize,
    pub thin: usize,
    pub seed: u64,
}

impl PosteriorConfig {
    /// The paper's chain: 100 walkers x 20,890 steps, burn-in 260, thin 42.
    pub fn paper(prior: SemiMajorAxisPrior) -> Self {
        Self {
            prior,
            emulator: EmulatorForm::Paper,
            artificial_points: true,
            n_walkers: 100,
            n_steps: 20_890,
            burn_in: 260,
            thin: 42,
            seed: 2021,
        }
    }

    /// Shorter chain for the default tests and the film export.
    pub fn quick(prior: SemiMajorAxisPrior) -> Self {
        Self {
            n_steps: 3_000,
            thin: 10,
            ..Self::paper(prior)
        }
    }
}

/// 16th, 50th and 84th percentiles.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Percentiles {
    pub p16: f64,
    pub p50: f64,
    pub p84: f64,
}

impl Percentiles {
    fn of(values: &mut [f64]) -> Self {
        Self {
            p16: quantile(values, 0.16),
            p50: quantile(values, 0.50),
            p84: quantile(values, 0.84),
        }
    }
}

/// Posterior summary.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OrbitPosterior {
    pub prior: SemiMajorAxisPrior,
    pub n_samples: usize,
    pub acceptance: f64,
    pub n_artificial: usize,
    pub length_scales: [f64; 4],
    pub noise_sd: f64,
    /// Root-mean-square leave-one-out residual of the emulator over the
    /// 121 simulations (ln-likelihood units).
    pub loo_rms: f64,
    pub mass: Percentiles,
    pub a: Percentiles,
    pub e: Percentiles,
    pub i_deg: Percentiles,
    pub q: Percentiles,
    pub aphelion: Percentiles,
    /// Emulated best orientation at the posterior samples (see module
    /// docs: a lower bound on the width).
    pub varpi_deg: Percentiles,
    pub omega_deg: Percentiles,
    /// Thinned (m9, a9, e9, i9 [deg]) samples.
    pub samples: Vec<[f64; 4]>,
}

/// Artificial low-likelihood nodes (see module docs).
fn artificial_points(
    form: EmulatorForm,
    sims: &[Bb21Simulation],
    floor: f64,
) -> Vec<([f64; 4], f64)> {
    let pts: Vec<[f64; 4]> = sims
        .iter()
        .map(|s| emulator_inputs(form, s.m9, s.a9, s.i9_deg, s.e9))
        .collect();
    let range: [f64; 4] = std::array::from_fn(|d| {
        let lo = pts.iter().map(|p| p[d]).fold(f64::INFINITY, f64::min);
        let hi = pts.iter().map(|p| p[d]).fold(f64::NEG_INFINITY, f64::max);
        hi - lo
    });
    let lattice = |(lo, hi): (f64, f64), k: usize| lo + (hi - lo) * k as f64 / 5.0;
    let mut out = Vec::new();
    for km in 0..6 {
        for ka in 0..6 {
            for ke in 0..6 {
                for ki in 0..6 {
                    let m = lattice(PRIOR_BOX[0], km);
                    let a = lattice(PRIOR_BOX[1], ka);
                    let e = lattice(PRIOR_BOX[2], ke);
                    let i = lattice(PRIOR_BOX[3], ki);
                    let x = emulator_inputs(form, m, a, i, e);
                    let near = pts.iter().any(|p| {
                        (0..4)
                            .map(|d| ((x[d] - p[d]) / range[d]).powi(2))
                            .sum::<f64>()
                            .sqrt()
                            < 0.5
                    });
                    if !near {
                        out.push((x, floor));
                    }
                }
            }
        }
    }
    out
}

/// Fit the paper's emulator to Table 2 (plus the artificial points).
/// Returns the GP, the number of artificial points and the RMS LOO residual
/// over the real simulations.
pub fn fit_emulator(form: EmulatorForm, artificial: bool) -> (ArdMatern32Gp, usize, f64) {
    let sims = bb21_simulations();
    let floor = sims
        .iter()
        .map(|s| s.ln_likelihood)
        .fold(f64::INFINITY, f64::min);
    let mut x: Vec<[f64; 4]> = sims
        .iter()
        .map(|s| emulator_inputs(form, s.m9, s.a9, s.i9_deg, s.e9))
        .collect();
    let mut y: Vec<f64> = sims.iter().map(|s| s.ln_likelihood).collect();
    let extra = if artificial {
        artificial_points(form, &sims, floor)
    } else {
        Vec::new()
    };
    for (p, v) in &extra {
        x.push(*p);
        y.push(*v);
    }
    let gp = ArdMatern32Gp::fit(&x, &y, form.bounds());
    let loo = gp.loo_residuals();
    let rms = (loo[..sims.len()].iter().map(|r| r * r).sum::<f64>() / sims.len() as f64).sqrt();
    (gp, extra.len(), rms)
}

fn log_prior(theta: &[f64], prior: SemiMajorAxisPrior) -> f64 {
    let inside = theta
        .iter()
        .zip(PRIOR_BOX.iter())
        .all(|(&v, &(lo, hi))| v >= lo && v <= hi);
    if !inside || theta[2] <= 0.0 || theta[3] <= 0.0 {
        return f64::NEG_INFINITY;
    }
    let (a, e, i) = (theta[1], theta[2], theta[3] * DEG2RAD);
    let lp_a = match prior {
        SemiMajorAxisPrior::Uniform => 0.0,
        SemiMajorAxisPrior::ClusterScattering => {
            let (alpha, beta, mu) = CLUSTER_PRIOR;
            let z = (a - mu) / beta;
            -(alpha + 1.0) * z.ln() - z.powf(-alpha)
        }
    };
    lp_a + i.sin().ln() + e.ln()
}

/// Emulate the Table 2 likelihoods and sample the posterior.
pub fn orbit_posterior(config: &PosteriorConfig) -> OrbitPosterior {
    let form = config.emulator;
    let (gp, n_artificial, loo_rms) = fit_emulator(form, config.artificial_points);
    let log_post = |theta: &[f64]| -> f64 {
        let lp = log_prior(theta, config.prior);
        if !lp.is_finite() {
            return lp;
        }
        lp + gp.predict_mean(&emulator_inputs(
            form, theta[0], theta[1], theta[3], theta[2],
        ))
    };

    // Start the walkers in the region the simulations favour, as the paper's
    // emcee run would; then let the chain move.
    let start_box = [(4.0, 8.0), (280.0, 500.0), (0.1, 0.4), (10.0, 22.0)];
    let init = init_walkers_in_box(config.n_walkers, &start_box, config.seed);
    let chain = EnsembleSampler::new(config.n_walkers).run(
        log_post,
        &init,
        config.n_steps,
        config.seed + 1,
    );
    let flat = chain.flat_samples(config.burn_in, config.thin);
    let samples: Vec<[f64; 4]> = flat.iter().map(|s| [s[0], s[1], s[2], s[3]]).collect();

    // Best-orientation emulators (same kernel form, targets from Table 2).
    let sims = bb21_simulations();
    let x: Vec<[f64; 4]> = sims
        .iter()
        .map(|s| emulator_inputs(form, s.m9, s.a9, s.i9_deg, s.e9))
        .collect();
    let gp_w = ArdMatern32Gp::fit(
        &x,
        &sims.iter().map(|s| s.varpi9_deg).collect::<Vec<_>>(),
        form.bounds(),
    );
    let gp_o = ArdMatern32Gp::fit(
        &x,
        &sims.iter().map(|s| s.omega9_deg).collect::<Vec<_>>(),
        form.bounds(),
    );

    let col = |f: &(dyn Fn(&[f64; 4]) -> f64 + Sync)| -> Percentiles {
        let mut v: Vec<f64> = samples.par_iter().map(f).collect();
        Percentiles::of(&mut v)
    };
    OrbitPosterior {
        prior: config.prior,
        n_samples: samples.len(),
        acceptance: chain.acceptance_rate,
        n_artificial,
        length_scales: gp.length_scales,
        noise_sd: gp.noise_var.sqrt(),
        loo_rms,
        mass: col(&|s| s[0]),
        a: col(&|s| s[1]),
        e: col(&|s| s[2]),
        i_deg: col(&|s| s[3]),
        q: col(&|s| s[1] * (1.0 - s[2])),
        aphelion: col(&|s| s[1] * (1.0 + s[2])),
        varpi_deg: col(&|s| gp_w.predict_mean(&emulator_inputs(form, s[0], s[1], s[3], s[2]))),
        omega_deg: col(&|s| gp_o.predict_mean(&emulator_inputs(form, s[0], s[1], s[3], s[2]))),
        samples,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_2_is_complete_and_self_consistent() {
        let sims = bb21_simulations();
        assert_eq!(sims.len(), 121);
        let best = sims
            .iter()
            .map(|s| s.ln_likelihood)
            .fold(f64::NEG_INFINITY, f64::max);
        assert_eq!(best, -172.9);
        // Delta-l is l minus the best, both rounded to 0.1.
        for s in &sims {
            assert!(
                (s.ln_likelihood - best - s.delta_ln_likelihood).abs() < 0.11,
                "{s:?}"
            );
        }
        // The text says 16,800-64,900 particles; the table runs from 13,600
        // to 120,500.
        let n_min = sims.iter().map(|s| s.n_particles).min().unwrap();
        let n_max = sims.iter().map(|s| s.n_particles).max().unwrap();
        assert_eq!((n_min, n_max), (13_600, 120_500));
    }
}
