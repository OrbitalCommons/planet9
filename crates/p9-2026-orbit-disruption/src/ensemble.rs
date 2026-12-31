//! The paper's 4.4 Gyr ensembles (Section 2, Table 2).
//!
//! Each run follows the giant planets and a massive P9 from the present
//! back over 4.4 Gyr through a random sequence of field stars:
//!
//! * stars arrive as a Poisson process at the paper's injected rate, with
//!   b² uniform; only those with b below [`EnsembleConfig::b_max_au`] are
//!   integrated (see below);
//! * each of those is integrated directly with the planets
//!   ([`integrate_window`]), from the star far inbound to far outbound;
//! * between two such stars P9 precesses secularly under the planets
//!   ([`propagate_secular`]) and its mean anomaly is redrawn (the gaps are
//!   thousands of orbits; the phase is not predictable).
//!
//! # Counting rule (Appendix G)
//!
//! Across each stellar passage δ = |Δa9| + a9|Δe9| + a9|ΔI9| is formed from
//! P9's elements before and after. A passage with δ above 10% of the
//! *initial* a9 is a close encounter (CE); n_CE sums them over the kept
//! runs, f = n_CE / N, and f* counts only those in the most recent 0.5 Gyr.
//! The a9 multiplying Δe9 and ΔI9 is taken as the pre-encounter value (the
//! paper does not say whether it is that or the initial one).
//!
//! The elements are P9's Jacobi elements at the two ends of the passage.
//! The paper's a9 (Fig. 4) is heliocentric and oscillates with Jupiter's
//! period; how its shift "across the CE" is read from that is not stated.
//! [`EnsembleResult::n_ce_heliocentric`] counts the same passages with
//! heliocentric elements at the same two instants.
//!
//! A run in which a star disrupts the giant planets is discarded, as the
//! paper discards its R107 (Section 3.3); N counts the kept runs.
//!
//! # The impact-parameter cut
//!
//! The paper integrates every star entering 1 pc (about 90,000 per run).
//! A star at b = 10⁴ AU changes a9 = 700 AU by under 1 AU, and all the
//! stars beyond that together random-walk a9 by a few AU over 4.4 Gyr,
//! against a 70 AU threshold. The default-suite runs use b < 2,500 AU
//! (about 12 stars per run). The ignored paper-scale test goes to
//! b < 10⁴ AU (about 190 stars per run, 70 times the cost): 5 of its 166
//! CEs lie beyond 2,500 AU, so the default cut loses about 3%.

use crate::encounter::{delta_metric, random_unit, Encounter};
use crate::population::StellarPopulation;
use crate::system::{
    giant_semimajor_axes, integrate_window, invariable_frame, outer_solar_system, p9_elements,
    place_p9, propagate_secular, P9Orbit, DT_DAYS, N_GIANTS, P9_SET_500, P9_SET_700,
};
use p9_core::constants::{GYR_DAYS, RAD2DEG, TWO_PI};
use p9_core::types::OrbitalElements;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use std::sync::OnceLock;

/// Worker threads used by every parallel loop in this crate.
pub const MAX_THREADS: usize = 6;

/// The crate's thread pool, capped at [`MAX_THREADS`].
pub fn pool() -> &'static rayon::ThreadPool {
    static POOL: OnceLock<rayon::ThreadPool> = OnceLock::new();
    POOL.get_or_init(|| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(MAX_THREADS)
            .build()
            .expect("thread pool")
    })
}

/// One ensemble set.
#[derive(Debug, Clone, Copy)]
pub struct EnsembleConfig {
    /// Present-day P9 orbit and mass.
    pub orbit: P9Orbit,
    /// Flyby sequences started (the paper: 120).
    pub n_runs: usize,
    /// Span of each run (Gyr).
    pub span_gyr: f64,
    /// Window for f* (Gyr).
    pub recent_gyr: f64,
    /// Largest impact parameter integrated (AU).
    pub b_max_au: f64,
    /// δ threshold as a fraction of the initial a9.
    pub threshold_frac: f64,
    /// Map step (days).
    pub dt_days: f64,
    pub seed: u64,
}

impl EnsembleConfig {
    /// The a9 = 500 AU set.
    pub fn set_500(n_runs: usize, b_max_au: f64) -> Self {
        Self {
            orbit: P9_SET_500,
            ..Self::set_700(n_runs, b_max_au)
        }
    }

    /// The a9 = 700 AU sets.
    pub fn set_700(n_runs: usize, b_max_au: f64) -> Self {
        Self {
            orbit: P9_SET_700,
            n_runs,
            span_gyr: 4.4,
            recent_gyr: 0.5,
            b_max_au,
            threshold_frac: 0.1,
            dt_days: DT_DAYS,
            seed: 261_202_363,
        }
    }
}

/// A close encounter (δ above threshold), in the columns of Table 1.
#[derive(Debug, Clone, Copy)]
pub struct CloseEncounter {
    pub run: usize,
    /// Look-back time (Gyr).
    pub t_gyr: f64,
    pub mass_solar: f64,
    /// Closest star–P9 distance (AU).
    pub d9_au: f64,
    pub b_au: f64,
    pub v_kms: f64,
    /// Impulse J = 2Gm/(vb) (m/s).
    pub impulse_ms: f64,
    /// Angle of the stellar velocity to the ecliptic (deg).
    pub theta_deg: f64,
    /// a9 before the encounter (AU).
    pub a_before_au: f64,
    pub da_au: f64,
    pub de: f64,
    pub di_deg: f64,
    pub delta_au: f64,
}

/// Per-run summary.
#[derive(Debug, Clone, Default)]
pub struct RunSummary {
    /// Stars integrated (b below the cut).
    pub n_encounters: usize,
    pub close_encounters: Vec<CloseEncounter>,
    /// Passages whose δ exceeds the threshold when it is formed from P9's
    /// heliocentric osculating elements instead (a diagnostic; see
    /// [`EnsembleResult::n_ce_heliocentric`]).
    pub n_ce_heliocentric: usize,
    /// P9 left unbound.
    pub ejected: bool,
    /// A star disrupted the giant planets; the run is discarded.
    pub discarded: bool,
    /// P9's perihelion fell inside 40 AU at some point.
    pub planet_crossing: bool,
    /// Extremes of a9(t) − a9(t0) over the run (AU).
    pub min_da_au: f64,
    pub max_da_au: f64,
    /// Smallest impact parameter drawn (AU).
    pub min_b_au: f64,
    /// Final a9 (AU), e9, I9 (deg).
    pub final_a_au: f64,
    pub final_e: f64,
    pub final_i_deg: f64,
}

/// Ensemble totals.
#[derive(Debug, Clone)]
pub struct EnsembleResult {
    pub config: EnsembleConfig,
    pub runs: Vec<RunSummary>,
}

impl EnsembleResult {
    /// Runs kept (not discarded for planetary disruption).
    pub fn kept(&self) -> impl Iterator<Item = &RunSummary> {
        self.runs.iter().filter(|r| !r.discarded)
    }
    /// N of Table 2.
    pub fn n_kept(&self) -> usize {
        self.kept().count()
    }
    pub fn n_discarded(&self) -> usize {
        self.runs.len() - self.n_kept()
    }
    /// Every CE of the kept runs.
    pub fn close_encounters(&self) -> impl Iterator<Item = &CloseEncounter> {
        self.kept().flat_map(|r| r.close_encounters.iter())
    }
    /// Table 2 n_CE.
    pub fn n_ce(&self) -> usize {
        self.close_encounters().count()
    }
    /// n_CE with δ formed from heliocentric osculating elements at the two
    /// ends of each passage. These carry the Sun's reflex motion about the
    /// planets, as the paper's a9 does (Fig. 4). The wobble alone can
    /// exceed the threshold, so this count grows with the number of
    /// passages examined; it is a diagnostic, not an estimate of Table 2.
    pub fn n_ce_heliocentric(&self) -> usize {
        self.kept().map(|r| r.n_ce_heliocentric).sum()
    }
    /// n_CE within the most recent `recent_gyr`.
    pub fn n_ce_recent(&self) -> usize {
        self.close_encounters()
            .filter(|c| c.t_gyr < self.config.recent_gyr)
            .count()
    }
    /// Table 2 f(4.4 Gyr) = n_CE / N.
    pub fn f_span(&self) -> f64 {
        self.n_ce() as f64 / self.n_kept() as f64
    }
    /// Table 2 f(0.5 Gyr): f scaled by τ / 4.4 Gyr.
    pub fn f_scaled_recent(&self) -> f64 {
        self.f_span() * self.config.recent_gyr / self.config.span_gyr
    }
    /// Table 2 f*(0.5 Gyr): CEs counted only in the most recent 0.5 Gyr.
    pub fn f_star_recent(&self) -> f64 {
        self.n_ce_recent() as f64 / self.n_kept() as f64
    }
    pub fn n_ejected(&self) -> usize {
        self.kept().filter(|r| r.ejected).count()
    }
    pub fn n_planet_crossing(&self) -> usize {
        self.kept().filter(|r| r.planet_crossing).count()
    }
    pub fn min_da_au(&self) -> f64 {
        self.kept().map(|r| r.min_da_au).fold(0.0, f64::min)
    }
    /// Largest a9 rise among the runs that keep P9 bound.
    pub fn max_da_au(&self) -> f64 {
        self.kept()
            .filter(|r| !r.ejected)
            .map(|r| r.max_da_au)
            .fold(0.0, f64::max)
    }
    /// Widest impact parameter of any CE (AU).
    pub fn max_b_ce_au(&self) -> f64 {
        self.close_encounters().map(|c| c.b_au).fold(0.0, f64::max)
    }
    pub fn n_encounters(&self) -> usize {
        self.kept().map(|r| r.n_encounters).sum()
    }
    /// Stars drawn with b < `b_au`, over all runs started.
    pub fn n_runs_with_b_below(&self, b_au: f64) -> usize {
        self.runs.iter().filter(|r| r.min_b_au < b_au).count()
    }
}

/// Star start/stop distance for a passage (AU): far enough that the star's
/// tide on P9 is ≲ 10⁻⁴ of the solar pull at both ends.
pub fn start_distance_au(el: &OrbitalElements, b_au: f64) -> f64 {
    (30.0 * el.a * (1.0 + el.e)).max(20.0 * b_au).max(30_000.0)
}

fn run_one(cfg: &EnsembleConfig, pop: &StellarPopulation, run: usize) -> RunSummary {
    let mut rng = rand::rngs::StdRng::seed_from_u64(cfg.seed.wrapping_add(run as u64 * 7919));
    let rate_per_gyr = pop.rate_within_per_myr(cfg.b_max_au) * 1e3;
    let a0 = cfg.orbit.a_au;
    let mut bodies = outer_solar_system(&cfg.orbit, rng.gen_range(0.0..TWO_PI));
    let frame = invariable_frame(&bodies);
    let giants0 = giant_semimajor_axes(&bodies);
    let mut s = RunSummary {
        min_b_au: f64::INFINITY,
        ..Default::default()
    };
    let (mut t, mut t_prev) = (0.0, 0.0);
    loop {
        // Poisson process: exponential gaps.
        let u: f64 = rng.gen::<f64>().max(1e-300);
        t += -u.ln() / rate_per_gyr;
        if t > cfg.span_gyr {
            break;
        }
        // Look-back integration: time runs backwards between stars.
        let mut el = propagate_secular(&p9_elements(&bodies), -(t - t_prev) * GYR_DAYS, &frame);
        t_prev = t;
        el.mean_anomaly = rng.gen_range(0.0..TWO_PI);
        place_p9(&mut bodies, &el);

        let star = pop.sample(&mut rng);
        let b = cfg.b_max_au * rng.gen::<f64>().sqrt();
        s.min_b_au = s.min_b_au.min(b);
        let s_hat = random_unit(&mut rng);
        let enc = Encounter::about_direction(&mut rng, star.mass_solar, star.speed_kms, b, s_hat);
        let res = integrate_window(&mut bodies, &enc, start_distance_au(&el, b), cfg.dt_days);
        s.n_encounters += 1;

        // Disrupted planets: a semi-major axis off by 10% or more, or unbound
        // (NaN-safe: a non-finite ratio counts as disrupted).
        let giants = giant_semimajor_axes(&bodies);
        let intact = |k: usize| (giants[k] / giants0[k] - 1.0).abs() < 0.1;
        if !(0..N_GIANTS).all(intact) {
            s.discarded = true;
            break;
        }
        let after = res.after;
        let unbound = !(after.e < 1.0 && after.a > 0.0);
        let delta = if unbound {
            f64::INFINITY
        } else {
            delta_metric(&res.before, &after)
        };
        let helio = res.after_heliocentric;
        if unbound
            || !(helio.e < 1.0 && helio.a > 0.0)
            || delta_metric(&res.before_heliocentric, &helio) > cfg.threshold_frac * a0
        {
            s.n_ce_heliocentric += 1;
        }
        if delta > cfg.threshold_frac * a0 {
            s.close_encounters.push(CloseEncounter {
                run,
                t_gyr: t,
                mass_solar: enc.mass_solar,
                d9_au: res.d9_min_au,
                b_au: b,
                v_kms: enc.v_inf_kms,
                impulse_ms: enc.impulse_ms(),
                theta_deg: enc.theta_deg(),
                a_before_au: res.before.a,
                da_au: after.a - res.before.a,
                de: after.e - res.before.e,
                di_deg: (after.i - res.before.i) * RAD2DEG,
                delta_au: delta,
            });
        }
        if unbound {
            s.ejected = true;
            break;
        }
        if after.a * (1.0 - after.e) < 40.0 {
            s.planet_crossing = true;
        }
        let da = after.a - a0;
        s.min_da_au = s.min_da_au.min(da);
        s.max_da_au = s.max_da_au.max(da);
    }
    let el = p9_elements(&bodies);
    s.final_a_au = el.a;
    s.final_e = el.e;
    s.final_i_deg = el.i * RAD2DEG;
    s
}

/// Run an ensemble set (parallel over runs, on [`pool`]).
pub fn run_ensemble(cfg: &EnsembleConfig, pop: &StellarPopulation) -> EnsembleResult {
    let runs = pool().install(|| {
        (0..cfg.n_runs)
            .into_par_iter()
            .map(|k| run_one(cfg, pop, k))
            .collect()
    });
    EnsembleResult { config: *cfg, runs }
}
