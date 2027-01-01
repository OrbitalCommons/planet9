//! The paper's posterior and an ensemble sampler for it (Section 2.3).
//!
//! The likelihood is Eq. (4): Gaussian in the difference between the
//! Doppler series of a trial solar system and that of the fiducial one,
//! with Σ = diag(σ_A²). The priors are flat: ±4σ₀ on each GM ("eight times
//! wider than the recent limits on the standard deviations"), 1-10 Earth
//! masses on GM₉, 200-1000 AU on d₉, and ±20° around the truth in α and δ
//! (the light blue bands of Fig. 2). The sampler is the Goodman & Weare
//! (2010) stretch move that `emcee` uses, started from the Gaussian ball
//! the paper describes and run until the Gelman-Rubin statistic of every
//! parameter is below 1.1.
//!
//! Every likelihood evaluation integrates the full cruise.

use crate::cruise::{Cruise, Params, I_D9, I_DEC, I_GM9, I_RA, N_PARAMS};
use crate::reference::{D9_AU, PRIOR_D9_AU, PRIOR_M9_EARTH, PRIOR_WIDTH_SIGMA_0, SIGMA_0_M3_S2};
use p9_core::analysis::thermal::C_LIGHT;
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rand_distr::StandardNormal;
use rayon::prelude::*;

/// σ₀ of Section 2.3 in AU³/day².
pub const SIGMA_0: f64 = SIGMA_0_M3_S2 * (DAY_S * DAY_S) / (AU_M * AU_M * AU_M);

/// Half-width of the flat prior on α and δ around the truth (degrees).
pub const PRIOR_ANGLE_DEG: f64 = 20.0;

/// Spread of the Gaussian ball the walkers start from: one σ₀ for each GM,
/// 1 Earth mass, 50 AU and 20° (Section 2.3).
pub const START_SPREAD: Coords = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 50.0, 20.0, 20.0];

/// Stretch-move scale; `emcee`'s default.
const STRETCH: f64 = 2.0;

/// Range-rate error per observation for an Allan deviation `sigma_a` (m/s):
/// Δv_r = c Δy₂ (Section 2.1) with Σ = diag(σ_A²) (Section 2.3).
pub fn range_rate_noise(sigma_a: f64) -> f64 {
    C_LIGHT * sigma_a
}

/// Sampler coordinates: the five GM offsets from the truth in units of σ₀,
/// the mass of Planet 9 in Earth masses, its distance in AU, and α and δ in
/// degrees.
pub type Coords = [f64; N_PARAMS];

/// One MCMC problem: a cruise, its ground-truth signal and the priors.
pub struct Problem {
    cruise: Cruise,
    truth: Params,
    /// Ground-truth range rate at the observations kept (m/s).
    data: Vec<f64>,
    cadence_days: usize,
    noise_m_s: f64,
    lower: Coords,
    upper: Coords,
}

impl Problem {
    /// The posterior for `cruise` with fiducial parameters `truth`, one
    /// observation every `cadence_days` and Allan deviation `sigma_a`.
    /// With `noise_seed` the ground truth is polluted with one realisation
    /// of the noise, as the companion paper does; without it the ground
    /// truth is the noise-free signal, as Eq. (4) is written.
    pub fn new(
        cruise: Cruise,
        truth: Params,
        sigma_a: f64,
        cadence_days: usize,
        noise_seed: Option<u64>,
    ) -> Self {
        let noise_m_s = range_rate_noise(sigma_a);
        let mut data: Vec<f64> = cruise
            .range_rates(&truth)
            .into_iter()
            .step_by(cadence_days)
            .collect();
        if let Some(seed) = noise_seed {
            let mut rng = StdRng::seed_from_u64(seed);
            for y in &mut data {
                *y += noise_m_s * rng.sample::<f64, _>(StandardNormal);
            }
        }
        let centre = to_coords(&truth, &truth);
        let half_gm = 0.5 * PRIOR_WIDTH_SIGMA_0;
        let mut lower = [-half_gm; N_PARAMS];
        let mut upper = [half_gm; N_PARAMS];
        (lower[I_GM9], upper[I_GM9]) = PRIOR_M9_EARTH;
        (lower[I_D9], upper[I_D9]) = PRIOR_D9_AU;
        for k in [I_RA, I_DEC] {
            lower[k] = centre[k] - PRIOR_ANGLE_DEG;
            upper[k] = centre[k] + PRIOR_ANGLE_DEG;
        }
        lower[I_DEC] = lower[I_DEC].max(-90.0);
        upper[I_DEC] = upper[I_DEC].min(90.0);
        Self {
            cruise,
            truth,
            data,
            cadence_days,
            noise_m_s,
            lower,
            upper,
        }
    }

    /// Number of observations in the data vector.
    pub fn n_data(&self) -> usize {
        self.data.len()
    }

    /// The truth in sampler coordinates.
    pub fn truth(&self) -> Coords {
        to_coords(&self.truth, &self.truth)
    }

    /// Physical parameters for sampler coordinates `u`.
    pub fn params(&self, u: &Coords) -> Params {
        let mut p = self.truth;
        for (k, value) in p.iter_mut().enumerate().take(I_GM9) {
            *value += u[k] * SIGMA_0;
        }
        p[I_GM9] = u[I_GM9] * EARTH_MASS_SOLAR * GM_SUN;
        p[I_D9] = u[I_D9];
        p[I_RA] = u[I_RA].to_radians();
        p[I_DEC] = u[I_DEC].to_radians();
        p
    }

    /// χ² of Eq. (4) (so that log L = −χ²/2).
    pub fn chi2(&self, u: &Coords) -> f64 {
        let model = self.cruise.range_rates(&self.params(u));
        let sum: f64 = model
            .iter()
            .step_by(self.cadence_days)
            .zip(&self.data)
            .map(|(m, d)| (m - d) * (m - d))
            .sum();
        sum / (self.noise_m_s * self.noise_m_s)
    }

    /// Whether `u` lies inside the flat priors.
    pub fn in_prior(&self, u: &Coords) -> bool {
        u.iter()
            .zip(self.lower.iter().zip(&self.upper))
            .all(|(x, (lo, hi))| x >= lo && x <= hi)
    }

    /// Log posterior up to a constant; −∞ outside the priors.
    pub fn log_posterior(&self, u: &Coords) -> f64 {
        if self.in_prior(u) {
            -0.5 * self.chi2(u)
        } else {
            f64::NEG_INFINITY
        }
    }

    /// Log density of the same posterior in the walkers' coordinates: the
    /// Jacobian of [`physical`] is (d₉/D9_AU)².
    fn log_density(&self, w: &Coords) -> f64 {
        if w[I_D9] <= 0.0 {
            return f64::NEG_INFINITY;
        }
        self.log_posterior(&physical(w)) + 2.0 * (w[I_D9] / D9_AU).ln()
    }
}

/// The walkers move in the pull GM₉/d₉² in place of the mass, because the
/// posterior is a thin curved ridge along GM₉ ∝ d₉² (Section 3.1) that
/// straight stretch moves cannot follow. Slot `I_GM9` of a walker holds the
/// mass that would give the same pull at `D9_AU`; this converts back.
fn physical(w: &Coords) -> Coords {
    let mut u = *w;
    u[I_GM9] = w[I_GM9] * (w[I_D9] / D9_AU).powi(2);
    u
}

/// Inverse of [`physical`].
fn walker(u: &Coords) -> Coords {
    let mut w = *u;
    w[I_GM9] = u[I_GM9] * (D9_AU / u[I_D9]).powi(2);
    w
}

/// Sampler coordinates of `p` relative to `truth`.
fn to_coords(p: &Params, truth: &Params) -> Coords {
    let mut u = [0.0; N_PARAMS];
    for k in 0..I_GM9 {
        u[k] = (p[k] - truth[k]) / SIGMA_0;
    }
    u[I_GM9] = p[I_GM9] / (EARTH_MASS_SOLAR * GM_SUN);
    u[I_D9] = p[I_D9];
    u[I_RA] = p[I_RA].to_degrees();
    u[I_DEC] = p[I_DEC].to_degrees();
    u
}

/// How long and how wide to run.
#[derive(Debug, Clone, Copy)]
pub struct SamplerConfig {
    /// Ensemble size (even).
    pub walkers: usize,
    /// Steps between convergence checks.
    pub block: usize,
    /// Steps kept at least; the kept window is the second half of the run.
    pub min_kept: usize,
    /// Give up after this many steps.
    pub max_steps: usize,
    /// Gelman-Rubin threshold; the paper's is 1.1.
    pub r_max: f64,
    /// Size of the starting ball in units of [`START_SPREAD`]. The paper's
    /// ball is 1; see [`TIGHT_START`] for why the runs here use less.
    pub start_scale: f64,
    pub seed: u64,
}

/// Starting ball used for the numbers of this crate, in units of the
/// paper's. The paper's ball is hundreds to thousands of times wider than
/// the posterior in GM of Jupiter and Uranus. At the baseline noise a run
/// started from it reaches the same widths (0.51° and 1.01° at
/// (40°, −15°)) in 13,000 steps, but with a thirty-fold better link a few
/// walkers are still stranded outside the posterior after 60,000 steps
/// (Gelman-Rubin 44). A ball narrower than the posterior in every
/// coordinate expands onto it within a few hundred steps and samples the
/// same distribution.
pub const TIGHT_START: f64 = 1.0e-5;

impl SamplerConfig {
    /// The run used for the paper-scale numbers.
    pub const PAPER: Self = Self {
        walkers: 64,
        block: 1000,
        min_kept: 2000,
        max_steps: 100_000,
        r_max: 1.1,
        start_scale: TIGHT_START,
        seed: 2023,
    };
    /// A shorter run for the default test suite.
    pub const REDUCED: Self = Self {
        walkers: 32,
        block: 500,
        min_kept: 1000,
        max_steps: 30_000,
        r_max: 1.1,
        start_scale: TIGHT_START,
        seed: 2023,
    };
}

/// The kept part of a run.
pub struct Chains {
    /// `samples[step][walker]`.
    pub samples: Vec<Vec<Coords>>,
    /// Steps run in total, including the discarded first half.
    pub steps: usize,
    /// Fraction of proposals accepted over the kept window.
    pub acceptance: f64,
    /// Largest Gelman-Rubin statistic over the nine parameters.
    pub r_hat: f64,
    /// Whether `r_hat` met the threshold before `max_steps`.
    pub converged: bool,
}

impl Chains {
    fn column(&self, k: usize) -> Vec<f64> {
        self.samples
            .iter()
            .flat_map(|step| step.iter().map(move |u| u[k]))
            .collect()
    }

    /// Posterior mean of coordinate `k`.
    pub fn mean(&self, k: usize) -> f64 {
        let x = self.column(k);
        x.iter().sum::<f64>() / x.len() as f64
    }

    /// Posterior standard deviation of coordinate `k`.
    pub fn std(&self, k: usize) -> f64 {
        let x = self.column(k);
        let mean = x.iter().sum::<f64>() / x.len() as f64;
        (x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (x.len() - 1) as f64).sqrt()
    }

    /// Half of the central 68.27% interval of coordinate `k`: the "width of
    /// the inferred MCMC posteriors (at 1σ level)".
    pub fn width(&self, k: usize) -> f64 {
        let mut x = self.column(k);
        x.sort_by(f64::total_cmp);
        let at = |q: f64| x[((x.len() - 1) as f64 * q).round() as usize];
        0.5 * (at(0.841_345) - at(0.158_655))
    }

    /// Correlation coefficient between coordinates `a` and `b`.
    pub fn correlation(&self, a: usize, b: usize) -> f64 {
        let (x, y) = (self.column(a), self.column(b));
        let (mx, my) = (self.mean(a), self.mean(b));
        let cov: f64 = x.iter().zip(&y).map(|(p, q)| (p - mx) * (q - my)).sum();
        cov / ((x.len() - 1) as f64 * self.std(a) * self.std(b))
    }

    /// Width of the right ascension (degrees of α, not of arc).
    pub fn delta_ra_deg(&self) -> f64 {
        self.width(I_RA)
    }

    /// Width of the declination (degrees).
    pub fn delta_dec_deg(&self) -> f64 {
        self.width(I_DEC)
    }
}

/// Gelman-Rubin statistic of each coordinate, every walker taken as one
/// chain over `samples[step][walker]`.
pub fn gelman_rubin(samples: &[Vec<Coords>]) -> Coords {
    let n = samples.len() as f64;
    let m = samples[0].len();
    std::array::from_fn(|k| {
        let means: Vec<f64> = (0..m)
            .map(|w| samples.iter().map(|s| s[w][k]).sum::<f64>() / n)
            .collect();
        let within: f64 = (0..m)
            .map(|w| {
                samples
                    .iter()
                    .map(|s| (s[w][k] - means[w]).powi(2))
                    .sum::<f64>()
                    / (n - 1.0)
            })
            .sum::<f64>()
            / m as f64;
        let grand = means.iter().sum::<f64>() / m as f64;
        let between: f64 =
            means.iter().map(|x| (x - grand).powi(2)).sum::<f64>() / (m as f64 - 1.0);
        (((n - 1.0) / n * within + between) / within).sqrt()
    })
}

/// Walkers drawn from a Gaussian ball around the truth, `scale` times the
/// paper's, redrawn until they fall inside the priors.
fn starting_ensemble(
    problem: &Problem,
    walkers: usize,
    scale: f64,
    rng: &mut StdRng,
) -> Vec<Coords> {
    let centre = problem.truth();
    (0..walkers)
        .map(|_| loop {
            let u: Coords = std::array::from_fn(|k| {
                centre[k] + scale * START_SPREAD[k] * rng.sample::<f64, _>(StandardNormal)
            });
            if problem.in_prior(&u) {
                break u;
            }
        })
        .collect()
}

/// One stretch-move update of the walkers in `active` against those in
/// `other`; returns the number accepted.
fn update_half(
    problem: &Problem,
    active: &mut [(Coords, f64)],
    other: &[(Coords, f64)],
    rng: &mut StdRng,
) -> usize {
    let draws: Vec<(usize, f64, f64)> = active
        .iter()
        .map(|_| {
            let partner = rng.gen_range(0..other.len());
            let z = ((STRETCH - 1.0) * rng.gen::<f64>() + 1.0).powi(2) / STRETCH;
            (partner, z, rng.gen::<f64>().ln())
        })
        .collect();
    active
        .par_iter_mut()
        .zip(draws)
        .map(|(walker, (partner, z, ln_u))| {
            let anchor = &other[partner].0;
            let proposal: Coords =
                std::array::from_fn(|k| anchor[k] + z * (walker.0[k] - anchor[k]));
            let lp = problem.log_density(&proposal);
            if ln_u < (N_PARAMS as f64 - 1.0) * z.ln() + lp - walker.1 {
                *walker = (proposal, lp);
                1
            } else {
                0
            }
        })
        .sum()
}

/// Sample `problem` until the second half of the run passes the
/// Gelman-Rubin test.
pub fn sample(problem: &Problem, config: &SamplerConfig) -> Chains {
    let mut rng = StdRng::seed_from_u64(config.seed);
    let start = starting_ensemble(problem, config.walkers, config.start_scale, &mut rng);
    let mut ensemble: Vec<(Coords, f64)> = start
        .into_par_iter()
        .map(|u| {
            let w = walker(&u);
            (w, problem.log_density(&w))
        })
        .collect();
    let half = config.walkers / 2;
    let mut history: Vec<Vec<Coords>> = Vec::new();
    let mut accepted: Vec<usize> = Vec::new();
    loop {
        for _ in 0..config.block {
            let (first, second) = ensemble.split_at_mut(half);
            let n = update_half(problem, first, second, &mut rng)
                + update_half(problem, second, first, &mut rng);
            accepted.push(n);
            history.push(ensemble.iter().map(|w| physical(&w.0)).collect());
        }
        let steps = history.len();
        let kept = &history[steps / 2..];
        let r_hat = gelman_rubin(kept).into_iter().fold(0.0, f64::max);
        let converged = r_hat <= config.r_max && kept.len() >= config.min_kept;
        if converged || steps >= config.max_steps {
            let acceptance = accepted[steps / 2..].iter().sum::<usize>() as f64
                / (kept.len() * config.walkers) as f64;
            return Chains {
                samples: kept.to_vec(),
                steps,
                acceptance,
                r_hat,
                converged,
            };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gelman_rubin_separates_mixed_from_stuck_chains() {
        let mut rng = StdRng::seed_from_u64(1);
        let mut draw = |offset: f64| -> Vec<Vec<Coords>> {
            (0..400)
                .map(|_| {
                    (0..8)
                        .map(|w| {
                            [offset * w as f64 + rng.sample::<f64, _>(StandardNormal); N_PARAMS]
                        })
                        .collect()
                })
                .collect()
        };
        let mixed = gelman_rubin(&draw(0.0));
        let stuck = gelman_rubin(&draw(1.0));
        assert!(mixed.iter().all(|r| (r - 1.0).abs() < 0.02), "{mixed:?}");
        assert!(stuck.iter().all(|r| *r > 2.0), "{stuck:?}");
    }
}
