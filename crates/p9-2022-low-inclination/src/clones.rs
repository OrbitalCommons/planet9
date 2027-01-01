//! N-body integration of 2016 SD106 clones under the four giant planets
//! (the paper's §3 stability run, at reduced scale).
//!
//! Clones are drawn from independent Gaussians on the published 1σ
//! uncertainties, truncated at 3σ (the paper drew 1000 clones within 3σ from
//! the full orbfit covariance, which is not published). Clone 0 is the
//! best-fit orbit. Section II explicitly calls the published elements
//! heliocentric. Their osculating epoch is not given: J2000 remains an
//! explicit assumption, with the planets at p9-core's J2000 states. The
//! integrator is p9-core's WHM; elements are recorded barycentric.

use nalgebra::Vector3;
use rand::rngs::StdRng;
use rand::SeedableRng;
use rand_distr::{Distribution, Normal};

use p9_core::constants::{GM_SUN, TWO_PI, YEAR_DAYS};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::integrator::whm::WhmIntegrator;
use p9_core::types::{cartesian_to_elements, MassiveBody, OrbitalElements, SimConfig, StateVector};

use crate::orbit::{
    elements_at_j2000, A_AU, E, I_DEG, NODE_DEG, PERI_DEG, SIGMA_A_AU, SIGMA_E, SIGMA_I_DEG,
    SIGMA_NODE_DEG, SIGMA_PERI_DEG, SIGMA_T_PERI_D, T_PERI_JD,
};
use crate::secular::{invariable_pole, orbit_normal};

/// Paper's initial time step for the clone run (§3): 180 days.
pub const DT_DAYS: f64 = 180.0;
/// Paper's ejection distance for the clone run (§3): 10,000 au.
pub const EJECTION_AU: f64 = 10_000.0;

/// GM of the Sun plus `bodies` (AU³/day²), for barycentric elements.
fn gm_total(bodies: &[MassiveBody]) -> f64 {
    GM_SUN + bodies.iter().map(|b| b.gm).sum::<f64>()
}

/// Sun's position and velocity relative to the barycentre of Sun + bodies.
fn sun_barycentric(bodies: &[MassiveBody]) -> (Vector3<f64>, Vector3<f64>) {
    let m_tot = 1.0 + bodies.iter().map(|b| b.mass).sum::<f64>();
    let mr: Vector3<f64> = bodies.iter().map(|b| b.mass * b.state.pos).sum();
    let mv: Vector3<f64> = bodies.iter().map(|b| b.mass * b.state.vel).sum();
    (-mr / m_tot, -mv / m_tot)
}

/// Barycentric osculating elements of a heliocentric test-particle state.
pub fn barycentric_elements(helio: &StateVector, bodies: &[MassiveBody]) -> OrbitalElements {
    let (rs, vs) = sun_barycentric(bodies);
    let bary = StateVector::new(helio.pos + rs, helio.vel + vs);
    cartesian_to_elements(&bary, gm_total(bodies))
}

/// Clone 0 is the best fit; the rest are Gaussian draws on the published
/// 1σ, each coordinate truncated at 3σ. Deterministic in `seed`.
pub fn sample_clones(n: usize, seed: u64) -> Vec<OrbitalElements> {
    let gm = GM_SUN;
    let mut rng = StdRng::seed_from_u64(seed);
    let unit = Normal::new(0.0, 1.0).expect("unit normal");
    let mut draw = |sigma: f64| loop {
        let z: f64 = unit.sample(&mut rng);
        if z.abs() <= 3.0 {
            return z * sigma;
        }
    };
    (0..n)
        .map(|k| {
            if k == 0 {
                elements_at_j2000(A_AU, E, I_DEG, NODE_DEG, PERI_DEG, T_PERI_JD, gm)
            } else {
                elements_at_j2000(
                    A_AU + draw(SIGMA_A_AU),
                    E + draw(SIGMA_E),
                    I_DEG + draw(SIGMA_I_DEG),
                    NODE_DEG + draw(SIGMA_NODE_DEG),
                    PERI_DEG + draw(SIGMA_PERI_DEG),
                    T_PERI_JD + draw(SIGMA_T_PERI_D),
                    gm,
                )
            }
        })
        .collect()
}

/// Sampled history of one clone.
#[derive(Debug, Clone, Default)]
pub struct CloneHistory {
    /// Whether the clone was still active at the end.
    pub survived: bool,
    /// Sample times (years).
    pub t_yr: Vec<f64>,
    /// Barycentric semi-major axis (au).
    pub a: Vec<f64>,
    /// Barycentric perihelion (au).
    pub q: Vec<f64>,
    /// Ecliptic inclination (rad).
    pub i: Vec<f64>,
    /// Unwrapped node angle of the orbit normal about the invariable pole
    /// (rad), measured in a fixed basis of the invariable plane.
    pub node_inv: Vec<f64>,
}

impl CloneHistory {
    /// Largest |q(t) − q(0)| (au).
    pub fn max_dq(&self) -> f64 {
        let q0 = self.q[0];
        self.q.iter().map(|q| (q - q0).abs()).fold(0.0, f64::max)
    }

    /// (min, max) ecliptic inclination (rad).
    pub fn i_range(&self) -> (f64, f64) {
        let lo = self.i.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = self.i.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        (lo, hi)
    }

    /// Nodal precession period about the invariable plane (years), from a
    /// least-squares slope of the unwrapped node angle against time.
    pub fn nodal_period_yr(&self) -> f64 {
        let n = self.t_yr.len() as f64;
        let mt = self.t_yr.iter().sum::<f64>() / n;
        let mp = self.node_inv.iter().sum::<f64>() / n;
        let (mut sxy, mut sxx) = (0.0, 0.0);
        for (t, p) in self.t_yr.iter().zip(&self.node_inv) {
            sxy += (t - mt) * (p - mp);
            sxx += (t - mt) * (t - mt);
        }
        TWO_PI / (sxy / sxx).abs()
    }
}

/// Integrate `clones` (heliocentric elements at assumed J2000) with the four giant
/// planets for `t_years`, at step `dt_days`, recording `n_samples` + 1
/// evenly spaced samples (including t = 0).
pub fn integrate_clones(
    clones: &[OrbitalElements],
    t_years: f64,
    dt_days: f64,
    n_samples: usize,
) -> Vec<CloneHistory> {
    let mut bodies = giant_planets_j2000();
    let pole = invariable_pole(&bodies);
    let u = Vector3::z().cross(&pole).normalize();
    let w = pole.cross(&u);
    let mut particles: Vec<StateVector> =
        clones.iter().map(|el| el.to_state_vector(GM_SUN)).collect();
    let mut active = vec![true; clones.len()];
    let mut hist = vec![CloneHistory::default(); clones.len()];

    let config = SimConfig {
        dt: dt_days,
        t_start: 0.0,
        t_end: t_years * YEAR_DAYS,
        removal_inner_au: 1.0,
        removal_outer_au: EJECTION_AU,
        snapshot_interval_days: f64::INFINITY,
        hybrid_changeover_hill: 3.0,
        bs_epsilon: 1e-11,
    };
    let integrator = WhmIntegrator::new();
    let n_steps = (t_years * YEAR_DAYS / dt_days).ceil() as usize;
    let every = (n_steps / n_samples.max(1)).max(1);

    let mut record = |step: usize, bodies: &[MassiveBody], ps: &[StateVector], act: &[bool]| {
        let t = step as f64 * dt_days / YEAR_DAYS;
        for (k, h) in hist.iter_mut().enumerate() {
            if !act[k] {
                continue;
            }
            let el = barycentric_elements(&ps[k], bodies);
            let nrm = orbit_normal(el.i, el.omega_big);
            let mut phi = nrm.dot(&w).atan2(nrm.dot(&u));
            if let Some(&prev) = h.node_inv.last() {
                phi += ((prev - phi) / TWO_PI).round() * TWO_PI;
            }
            h.t_yr.push(t);
            h.a.push(el.a);
            h.q.push(el.a * (1.0 - el.e));
            h.i.push(el.i);
            h.node_inv.push(phi);
        }
    };

    record(0, &bodies, &particles, &active);
    for step in 1..=n_steps {
        integrator.step(&mut bodies, &mut particles, &mut active, dt_days, &config);
        if step % every == 0 || step == n_steps {
            record(step, &bodies, &particles, &active);
        }
    }
    for (h, a) in hist.iter_mut().zip(&active) {
        h.survived = *a;
    }
    hist
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbit::nominal_elements;

    #[test]
    fn paper_heliocentric_elements_are_not_reinterpreted_as_barycentric() {
        let clones = sample_clones(1, 2022);
        let expected = nominal_elements().to_state_vector(GM_SUN);
        let actual = clones[0].to_state_vector(GM_SUN);
        assert!((actual.pos - expected.pos).norm() < 1e-12);
        assert!((actual.vel - expected.vel).norm() < 1e-12);
        let bary = barycentric_elements(&expected, &giant_planets_j2000());
        let history = integrate_clones(&clones, 0.0, DT_DAYS, 1);
        assert!((history[0].a[0] - bary.a).abs() < 1e-10);
        // An initial barycentric output need not equal the supplied heliocentric a.
        assert!((history[0].a[0] - A_AU).abs() > 0.1);
    }
}
