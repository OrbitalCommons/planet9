//! Reduced secular model of the Appendix D mechanism: a massless planetesimal
//! caught in apsidal co-precession (a secular resonance) with one massive
//! planetesimal of the self-gravitating disk.
//!
//! Both bodies precess under the orbit-averaged giant planets (the four
//! planets of [`GIANT_PLANETS`] as an effective J2 via [`effective_j2`]). The
//! massive planetesimal is held on a fixed (a_p, e_p) ellipse whose apse
//! turns at its own planetary rate g_p. The massless body's (e, ϖ) evolve
//! under Lagrange's planetary equations with
//!
//! ```text
//!   R(e, Δϖ) = −H,   H = numerical_secular_hamiltonian(a, e, 0, Δϖ, 0, a_p, e_p, Gm_p, …)
//!   de/dt  = −√(1−e²)/(n a² e) ∂R/∂Δϖ
//!   dΔϖ/dt = g_pl(a, e) + √(1−e²)/(n a² e) ∂R/∂e − g_p
//! ```
//!
//! i.e. the exact Gauss-ring double average of the 1/Δ interaction from
//! `p9_core::analysis::secular`, written in the frame co-rotating with the
//! massive body's apse. When the total rate dΔϖ/dt is small, Δϖ librates
//! instead of circulating, the torque ∂R/∂Δϖ no longer averages out, and e
//! is driven secularly: this is the "rates of changes of π are almost the
//! same" condition of Appendix D. The mutual term ∂R/∂e is not negligible
//! next to g_pl − g_p: for a < a_res (the planet-only co-precession radius
//! from [`resonant_semi_major_axis`]) it locks Δϖ even though the planets
//! alone would turn the two apses at different rates, and the lift grows as
//! the orbits approach each other; for a > a_res Δϖ circulates and the lift
//! is small. Because g_pl ∝ (1 − e²)⁻², the drift in e itself detunes the
//! lock, so the perihelion gain is self-limited rather than set by hand.
//!
//! Simplifications: coplanar orbits with a softening length standing in for
//! the mutual inclination (the paper's orbits have i ≈ 20°); one massive
//! perturber instead of 170; the perturber's own orbit and precession are
//! fixed; no Neptune scattering (the secular model is blind to close
//! encounters at q ≈ 35 au); no galactic tide.

use p9_core::analysis::elements::mean_motion;
use p9_core::analysis::secular::numerical_secular_hamiltonian;
use p9_core::constants::{EARTH_MASS_SOLAR, G_AU3_MSUN_DAY2, YEAR_DAYS};
use p9_core::forces::j2_secular::effective_j2;
use p9_core::initial_conditions::giant_planets::GIANT_PLANETS;

/// Σ J2_eff R² of the four giant planets on their present orbits (AU²).
pub fn planets_j2r2() -> f64 {
    GIANT_PLANETS
        .iter()
        .map(|&(m, a_pl)| effective_j2(m, a_pl, 1.0))
        .sum()
}

/// Apsidal precession rate (rad/day) of an orbit (a, e) driven by the
/// orbit-averaged giant planets: g = (3/2) n J2R² / (a² (1 − e²)²).
pub fn planet_precession_rate(a: f64, e: f64) -> f64 {
    let n = mean_motion(a);
    let one_minus_e2 = 1.0 - e * e;
    1.5 * n * planets_j2r2() / (a * a * one_minus_e2 * one_minus_e2)
}

/// Semi-major axis (AU) at which an orbit of fixed perihelion `q` precesses
/// at the planetary rate `g` (rad/day). With q fixed, g_pl(a, 1 − q/a) falls
/// monotonically with a, so the root is found by bisection on [q, 100 q].
pub fn resonant_semi_major_axis(g: f64, q: f64) -> f64 {
    let (mut lo, mut hi) = (1.0001 * q, 100.0 * q);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if planet_precession_rate(mid, 1.0 - q / mid) > g {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Default softening, as a fraction of a_p. A 0.05 a_p length is the vertical
/// offset of two orbits a few degrees apart at the perturber's semi-major
/// axis; the perihelion lift moves by < 1 au between 0.05 and 0.1 (see
/// tests/headline.rs).
pub const SOFTENING_FRAC: f64 = 0.05;

/// Gauss nodes per anomaly; 48 and 128 agree on the lift to 0.05 au.
pub const N_QUAD: usize = 48;

/// RK4 step (Myr); 1, 2 and 5 Myr agree on the lift to 0.01 au.
pub const DT_MYR: f64 = 5.0;

/// Integration span (Myr): the 4 Gyr of the paper's runs.
pub const T_END_MYR: f64 = 4000.0;

/// Configuration of the two-body secular problem.
#[derive(Debug, Clone, Copy)]
pub struct ResonanceConfig {
    /// Massive planetesimal mass (Earth masses).
    pub m_p_earth: f64,
    /// Massive planetesimal semi-major axis (AU).
    pub a_p: f64,
    /// Massive planetesimal perihelion (AU).
    pub q_p: f64,
    /// Massless planetesimal semi-major axis (AU).
    pub a: f64,
    /// Massless planetesimal initial perihelion (AU).
    pub q0: f64,
    /// Initial apsidal offset Δϖ = ϖ − ϖ_p (rad).
    pub dvarpi0: f64,
    /// Softening length as a fraction of a_p (stands in for mutual inclination).
    pub softening_frac: f64,
    /// Gauss quadrature nodes per anomaly.
    pub n_quad: usize,
}

impl ResonanceConfig {
    /// A massless body placed exactly in apsidal co-precession with the
    /// massive one: its semi-major axis is the one at which, with perihelion
    /// `q0`, the planets turn its apse at the massive body's rate g_p.
    pub fn co_precessing(m_p_earth: f64, a_p: f64, q_p: f64, q0: f64, dvarpi0: f64) -> Self {
        let g_p = planet_precession_rate(a_p, 1.0 - q_p / a_p);
        ResonanceConfig {
            m_p_earth,
            a_p,
            q_p,
            a: resonant_semi_major_axis(g_p, q0),
            q0,
            dvarpi0,
            softening_frac: SOFTENING_FRAC,
            n_quad: N_QUAD,
        }
    }

    /// Perturber eccentricity.
    pub fn e_p(&self) -> f64 {
        1.0 - self.q_p / self.a_p
    }
    /// Perturber GM (AU³/day²).
    pub fn gm_p(&self) -> f64 {
        self.m_p_earth * EARTH_MASS_SOLAR * G_AU3_MSUN_DAY2
    }
    /// Disturbing function R(e, Δϖ) = −H per unit mass (AU²/day²).
    pub fn disturbing_function(&self, e: f64, dvarpi: f64) -> f64 {
        -numerical_secular_hamiltonian(
            self.a,
            e,
            0.0,
            dvarpi,
            0.0,
            self.a_p,
            self.e_p(),
            self.gm_p(),
            self.n_quad,
            self.softening_frac * self.a_p,
        )
    }

    /// Time derivatives (de/dt, dΔϖ/dt) in 1/day.
    pub fn rates(&self, e: f64, dvarpi: f64) -> (f64, f64) {
        let he = 1e-4;
        let hw = 1e-3;
        let dr_de = (self.disturbing_function(e + he, dvarpi)
            - self.disturbing_function(e - he, dvarpi))
            / (2.0 * he);
        let dr_dw = (self.disturbing_function(e, dvarpi + hw)
            - self.disturbing_function(e, dvarpi - hw))
            / (2.0 * hw);
        let n = mean_motion(self.a);
        let pref = (1.0 - e * e).sqrt() / (n * self.a * self.a * e);
        let g_p = planet_precession_rate(self.a_p, self.e_p());
        let de = -pref * dr_dw;
        let dw = planet_precession_rate(self.a, e) + pref * dr_de - g_p;
        (de, dw)
    }
}

/// Result of a secular integration.
#[derive(Debug, Clone)]
pub struct ResonanceRun {
    /// Sample times (Myr).
    pub t_myr: Vec<f64>,
    /// Perihelion distance (AU) at each sample.
    pub q: Vec<f64>,
    /// Apsidal offset Δϖ (rad) at each sample.
    pub dvarpi: Vec<f64>,
}

impl ResonanceRun {
    /// Largest perihelion reached and the time (Myr) it was first reached.
    pub fn q_max(&self) -> (f64, f64) {
        self.q.iter().zip(&self.t_myr).fold(
            (f64::MIN, 0.0),
            |acc, (&q, &t)| {
                if q > acc.0 {
                    (q, t)
                } else {
                    acc
                }
            },
        )
    }

    /// True if Δϖ stays within one turn over the whole run (libration, the
    /// apses locked) rather than circulating.
    pub fn librates(&self) -> bool {
        let (lo, hi) = self
            .dvarpi
            .iter()
            .fold((f64::MAX, f64::MIN), |(lo, hi), &w| (lo.min(w), hi.max(w)));
        hi - lo < std::f64::consts::TAU
    }
}

/// Integrate the secular equations with fixed-step RK4 for `t_end_myr`
/// using a `dt_myr` step.
pub fn integrate(cfg: &ResonanceConfig, t_end_myr: f64, dt_myr: f64) -> ResonanceRun {
    let dt = dt_myr * 1e6 * YEAR_DAYS;
    let n_steps = (t_end_myr / dt_myr).round() as usize;
    let mut e = 1.0 - cfg.q0 / cfg.a;
    let mut w = cfg.dvarpi0;
    let mut run = ResonanceRun {
        t_myr: Vec::with_capacity(n_steps + 1),
        q: Vec::with_capacity(n_steps + 1),
        dvarpi: Vec::with_capacity(n_steps + 1),
    };
    run.t_myr.push(0.0);
    run.q.push(cfg.a * (1.0 - e));
    run.dvarpi.push(w);
    for step in 1..=n_steps {
        let (k1e, k1w) = cfg.rates(e, w);
        let (k2e, k2w) = cfg.rates(e + 0.5 * dt * k1e, w + 0.5 * dt * k1w);
        let (k3e, k3w) = cfg.rates(e + 0.5 * dt * k2e, w + 0.5 * dt * k2w);
        let (k4e, k4w) = cfg.rates(e + dt * k3e, w + dt * k3w);
        e += dt / 6.0 * (k1e + 2.0 * k2e + 2.0 * k3e + k4e);
        w += dt / 6.0 * (k1w + 2.0 * k2w + 2.0 * k3w + k4w);
        run.t_myr.push(step as f64 * dt_myr);
        run.q.push(cfg.a * (1.0 - e));
        run.dvarpi.push(w);
    }
    run
}

/// Best perihelion lift over a scan of initial apsidal offsets.
#[derive(Debug, Clone, Copy)]
pub struct PhaseScan {
    /// Largest perihelion reached in 4 Gyr over all initial phases (AU).
    pub q_max: f64,
    /// Initial Δϖ (rad) that gave it.
    pub dvarpi0: f64,
    /// First time (Myr) that run reached 90% of its perihelion gain.
    pub t_rise_myr: f64,
    /// Whether Δϖ librated in that run (see [`ResonanceRun::librates`]).
    pub librates: bool,
}

/// Scan `n_phases` initial offsets Δϖ₀ = 2πk/n over 4 Gyr and keep the run
/// with the largest perihelion.
pub fn scan_phases(base: &ResonanceConfig, n_phases: usize) -> PhaseScan {
    let mut best = PhaseScan {
        q_max: f64::MIN,
        dvarpi0: 0.0,
        t_rise_myr: 0.0,
        librates: false,
    };
    for k in 0..n_phases {
        let cfg = ResonanceConfig {
            dvarpi0: std::f64::consts::TAU * k as f64 / n_phases as f64,
            ..*base
        };
        let run = integrate(&cfg, T_END_MYR, DT_MYR);
        let (q_max, _) = run.q_max();
        if q_max > best.q_max {
            let threshold = cfg.q0 + 0.9 * (q_max - cfg.q0);
            let t_rise_myr = run
                .q
                .iter()
                .zip(&run.t_myr)
                .find(|(&q, _)| q >= threshold)
                .map_or(0.0, |(_, &t)| t);
            best = PhaseScan {
                q_max,
                dvarpi0: cfg.dvarpi0,
                t_rise_myr,
                librates: run.librates(),
            };
        }
    }
    best
}

/// Perturber mass (Earth masses) needed for the best-phase perihelion to
/// reach `q_target`, by bisection in log mass on [m_lo, m_hi].
pub fn mass_for_lift(
    a_p: f64,
    q_p: f64,
    q0: f64,
    q_target: f64,
    n_phases: usize,
    (m_lo, m_hi): (f64, f64),
) -> f64 {
    let (mut lo, mut hi) = (m_lo.ln(), m_hi.ln());
    for _ in 0..12 {
        let mid = 0.5 * (lo + hi);
        let cfg = ResonanceConfig::co_precessing(mid.exp(), a_p, q_p, q0, 0.0);
        if scan_phases(&cfg, n_phases).q_max < q_target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (0.5 * (lo + hi)).exp()
}
