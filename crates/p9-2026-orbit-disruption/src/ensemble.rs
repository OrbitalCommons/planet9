//! Monte Carlo version of the paper's 4.4 Gyr ensembles (Section 2, Table 2).
//!
//! Each run is a Poisson sequence of field-star encounters with impact
//! parameter below [`EnsembleConfig::b_max_au`] over 4.4 Gyr. Every
//! encounter is integrated with [`integrate_flyby`]; P9 carries its altered
//! orbit into the next encounter. Between encounters P9's mean anomaly is
//! redrawn (the gaps are ≫ its period); its orientation is kept, which does
//! not bias anything because the stellar directions are isotropic. The time
//! axis runs from the present (t = 0, P9 on its assumed present orbit) into
//! the past, as in the paper's backward integrations, so f* counts the
//! encounters in the first 0.5 Gyr of each run.
//!
//! Every encounter whose shift metric δ exceeds 10% of the initial a9 is
//! counted (n_CE); f = n_CE / N_runs as in Table 2.

use crate::encounter::{delta_metric, integrate_flyby, Encounter};
use crate::population::StellarPopulation;
use p9_core::constants::{DEG2RAD, GM_SUN, TWO_PI};
use p9_core::types::OrbitalElements;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;

/// One ensemble set.
#[derive(Debug, Clone, Copy)]
pub struct EnsembleConfig {
    /// Initial (present-day) P9 orbit: a (AU), e, I (deg).
    pub a9_au: f64,
    pub e9: f64,
    pub i9_deg: f64,
    pub n_runs: usize,
    /// Span of each run (Gyr).
    pub span_gyr: f64,
    /// Window for f* (Gyr).
    pub recent_gyr: f64,
    /// Largest impact parameter simulated (AU).
    pub b_max_au: f64,
    /// δ threshold as a fraction of the initial a9.
    pub threshold_frac: f64,
    pub rel_tol: f64,
    pub seed: u64,
}

impl EnsembleConfig {
    /// Batygin & Brown (2021) orbit of the paper's first set
    /// (a9 = 500 AU, e9 = 0.25, I9 = 20°, Fig. 2 caption).
    pub fn set_500(n_runs: usize) -> Self {
        Self {
            a9_au: 500.0,
            e9: 0.25,
            i9_deg: 20.0,
            ..Self::set_700(n_runs)
        }
    }

    /// de la Fuente Marcos et al. (2016) orbit of the 700 AU sets
    /// (a9 = 700 AU, e9 = 0.6, I9 = 30°, Fig. 2 caption).
    pub fn set_700(n_runs: usize) -> Self {
        Self {
            a9_au: 700.0,
            e9: 0.6,
            i9_deg: 30.0,
            n_runs,
            span_gyr: 4.4,
            recent_gyr: 0.5,
            b_max_au: 10_000.0,
            threshold_frac: 0.1,
            rel_tol: 1e-10,
            seed: 261_202_363,
        }
    }
}

/// Per-run summary.
#[derive(Debug, Clone, Copy, Default)]
pub struct RunSummary {
    pub n_encounters: usize,
    /// Encounters with δ above threshold.
    pub n_ce: usize,
    /// Of those, within the first `recent_gyr`.
    pub n_ce_recent: usize,
    pub ejected: bool,
    /// Extremes of a9(t) − a9(t0) over the run (AU).
    pub min_da_au: f64,
    pub max_da_au: f64,
    /// Largest impact parameter of an above-threshold encounter (AU).
    pub max_b_ce_au: f64,
    /// Smallest impact parameter drawn (AU).
    pub min_b_au: f64,
}

/// Ensemble totals.
#[derive(Debug, Clone)]
pub struct EnsembleResult {
    pub config: EnsembleConfig,
    pub runs: Vec<RunSummary>,
}

impl EnsembleResult {
    pub fn n_ce(&self) -> usize {
        self.runs.iter().map(|r| r.n_ce).sum()
    }
    /// Table 2 f(4.4 Gyr) = n_CE / N.
    pub fn f_span(&self) -> f64 {
        self.n_ce() as f64 / self.runs.len() as f64
    }
    /// Table 2 f(0.5 Gyr): f scaled by τ / 4.4 Gyr.
    pub fn f_scaled_recent(&self) -> f64 {
        self.f_span() * self.config.recent_gyr / self.config.span_gyr
    }
    /// Table 2 f*(0.5 Gyr): encounters counted only in the first 0.5 Gyr.
    pub fn f_star_recent(&self) -> f64 {
        self.runs.iter().map(|r| r.n_ce_recent).sum::<usize>() as f64 / self.runs.len() as f64
    }
    pub fn n_ejected(&self) -> usize {
        self.runs.iter().filter(|r| r.ejected).count()
    }
    pub fn min_da_au(&self) -> f64 {
        self.runs.iter().map(|r| r.min_da_au).fold(0.0, f64::min)
    }
    pub fn max_da_au(&self) -> f64 {
        self.runs.iter().map(|r| r.max_da_au).fold(0.0, f64::max)
    }
    pub fn max_b_ce_au(&self) -> f64 {
        self.runs.iter().map(|r| r.max_b_ce_au).fold(0.0, f64::max)
    }
    pub fn n_encounters(&self) -> usize {
        self.runs.iter().map(|r| r.n_encounters).sum()
    }
    /// Runs that drew an encounter with b < `b_au`.
    pub fn n_runs_with_b_below(&self, b_au: f64) -> usize {
        self.runs.iter().filter(|r| r.min_b_au < b_au).count()
    }
}

/// Star start/stop distance for a flyby (AU): far enough that the star's
/// tide on P9 is ≲ 10⁻⁴ of the solar pull at both ends.
fn start_distance_au(el: &OrbitalElements, b_au: f64) -> f64 {
    (30.0 * el.a * (1.0 + el.e)).max(20.0 * b_au).max(30_000.0)
}

fn run_one(cfg: &EnsembleConfig, pop: &StellarPopulation, run: usize) -> RunSummary {
    let mut rng = rand::rngs::StdRng::seed_from_u64(cfg.seed.wrapping_add(run as u64 * 7919));
    let rate_per_gyr = pop.rate_within_per_myr(cfg.b_max_au) * 1e3;
    // Poisson process: exponential gaps.
    let mut times = Vec::new();
    let mut t = 0.0;
    loop {
        let u: f64 = rng.gen::<f64>().max(1e-300);
        t += -u.ln() / rate_per_gyr;
        if t > cfg.span_gyr {
            break;
        }
        times.push(t);
    }
    let mut el = OrbitalElements {
        a: cfg.a9_au,
        e: cfg.e9,
        i: cfg.i9_deg * DEG2RAD,
        omega_big: rng.gen_range(0.0..TWO_PI),
        omega: rng.gen_range(0.0..TWO_PI),
        mean_anomaly: 0.0,
    };
    let mut s = RunSummary {
        n_encounters: times.len(),
        min_b_au: f64::INFINITY,
        ..Default::default()
    };
    for &t in &times {
        let m = pop.sample_mass(&mut rng);
        let v = pop.sample_speed_kms(&mut rng);
        let b = cfg.b_max_au * rng.gen::<f64>().sqrt();
        s.min_b_au = s.min_b_au.min(b);
        let enc = Encounter::random_orientation(&mut rng, m, v, b);
        el.mean_anomaly = rng.gen_range(0.0..TWO_PI);
        let p9 = el.to_state_vector(GM_SUN);
        let res = integrate_flyby(&enc, p9, start_distance_au(&el, b), cfg.rel_tol);
        let Some(after) = res.after else {
            s.ejected = true;
            s.n_ce += 1;
            if t < cfg.recent_gyr {
                s.n_ce_recent += 1;
            }
            break;
        };
        if delta_metric(&res.before, &after) > cfg.threshold_frac * cfg.a9_au {
            s.n_ce += 1;
            if t < cfg.recent_gyr {
                s.n_ce_recent += 1;
            }
            s.max_b_ce_au = s.max_b_ce_au.max(b);
        }
        el = after;
        let da = el.a - cfg.a9_au;
        s.min_da_au = s.min_da_au.min(da);
        s.max_da_au = s.max_da_au.max(da);
    }
    s
}

/// Run an ensemble set (parallel over runs).
pub fn run_ensemble(cfg: &EnsembleConfig, pop: &StellarPopulation) -> EnsembleResult {
    let runs = (0..cfg.n_runs)
        .into_par_iter()
        .map(|k| run_one(cfg, pop, k))
        .collect();
    EnsembleResult { config: *cfg, runs }
}
