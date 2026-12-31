//! Shared N-body set-up for the paper's three simulations (Section 2).
//!
//! The paper integrates with Mercury6's hybrid Wisdom-Holman / Bulirsch-Stoer
//! scheme, accuracy 1e-12, initial step 100 days, ejection at 1e4 AU, the four
//! outer planets, massless test particles, output every 10 ka. This module
//! binds those settings to `p9_core::integrator::hybrid`, which is the same
//! algorithm (Chambers 1999).
//!
//! Differences from the paper's set-up that this module cannot remove:
//!
//! - `p9_core`'s hybrid step keeps the 100-day step fixed outside the
//!   changeover radius and does not detect collisions with planets, only
//!   removal inside the solar radius or beyond the ejection distance. A
//!   particle whose Bulirsch-Stoer encounter step does not converge after 20
//!   halvings is retired as unresolved; those are counted, not called
//!   collisions.
//! - The changeover radius (3 Hill radii, Mercury6's default) is not stated in
//!   the paper.
//! - Planet states come from `giant_planets_j2000` (DE440 at J2000) advanced
//!   to the Table 1 epoch by the same integrator; the paper does not say where
//!   its planet states come from.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;

use p9_core::constants::{GM_EARTH_MOON, GM_MARS, GM_MERCURY, GM_SUN, GM_VENUS, YEAR_DAYS};
use p9_core::forces::j2_secular::effective_j2;
use p9_core::forces::ExtraForce;
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::integrator::hybrid::hybrid_step_with_forces;
use p9_core::integrator::kick::j2_acceleration;
use p9_core::types::{
    cartesian_to_elements, elements_to_cartesian, MassiveBody, OrbitalElements, SimConfig,
    StateVector,
};

use crate::published::{BS_ACCURACY, EJECTION_DISTANCE_AU, OUTPUT_INTERVAL_YR, TABLE1_EPOCH_JED};

/// Julian date of J2000.0, the epoch of `giant_planets_j2000`.
pub const J2000_JD: f64 = 2_451_545.0;

/// Changeover radius in Hill radii (Mercury6 default; not stated in the paper).
pub const CHANGEOVER_HILL: f64 = 3.0;

/// Default worker-thread count for the ensemble runs.
pub const DEFAULT_THREADS: usize = 4;

/// Hybrid steps of `dt_days` between two 10 ka outputs (36525 at the paper's
/// 100-day step).
pub fn steps_per_output(dt_days: f64) -> usize {
    (OUTPUT_INTERVAL_YR * YEAR_DAYS / dt_days).round() as usize
}

/// The four outer planets at the epoch of Table 1 (JED 2,457,800.5).
///
/// The J2000 DE440 states are advanced 6255.5 days with the hybrid integrator
/// at a ~5-day step (no test particles), so the clones of Table 1 start with
/// Jupiter at the right phase for the 1:-1 resonance.
pub fn planets_at_table1_epoch() -> Vec<MassiveBody> {
    let span = TABLE1_EPOCH_JED - J2000_JD;
    let n = (span / 5.0).ceil() as usize;
    let dt = span / n as f64;
    let config = sim_config(dt, 0.0);
    let mut bodies = giant_planets_j2000();
    for _ in 0..n {
        hybrid_step_with_forces(&mut bodies, &mut [], &mut [], dt, &config, &[]);
    }
    bodies
}

/// The paper's integrator settings with a given step and solar removal radius.
pub fn sim_config(dt_days: f64, sun_radius_au: f64) -> SimConfig {
    SimConfig {
        dt: dt_days,
        t_start: 0.0,
        t_end: f64::INFINITY,
        removal_inner_au: sun_radius_au,
        removal_outer_au: EJECTION_DISTANCE_AU,
        snapshot_interval_days: OUTPUT_INTERVAL_YR * YEAR_DAYS,
        hybrid_changeover_hill: CHANGEOVER_HILL,
        bs_epsilon: BS_ACCURACY,
    }
}

/// Effective solar J2 (reference radius 1 AU) standing in for the orbit-averaged
/// terrestrial planets, as used in the paper's S2 and S3 ("an effective J2
/// moment is added to the Sun to approximate the influence of the inner
/// planets"). The paper does not give its value; this is the standard
/// J2 = 1/2 sum (m_i / M_sun) a_i^2.
pub fn inner_planet_j2() -> f64 {
    effective_j2(GM_MERCURY / GM_SUN, 0.387_098, 1.0)
        + effective_j2(GM_VENUS / GM_SUN, 0.723_332, 1.0)
        + effective_j2(GM_EARTH_MOON / GM_SUN, 1.0, 1.0)
        + effective_j2(GM_MARS / GM_SUN, 1.523_679, 1.0)
}

/// The inner-planet J2 as a kick-stage force about the ecliptic pole.
pub fn inner_planet_j2_force() -> ExtraForce {
    let j2 = inner_planet_j2();
    ExtraForce::Custom(Arc::new(move |pos| {
        j2_acceleration(pos, GM_SUN, 1.0, j2, None)
    }))
}

/// One integration: massive bodies, test particles and the bookkeeping needed
/// to run it backward in time.
///
/// A backward run is a forward run of the time-reversed system (all
/// velocities negated); [`System::elements`] undoes the reversal so callers
/// always see physical, forward-time orbital elements.
pub struct System {
    pub bodies: Vec<MassiveBody>,
    pub particles: Vec<StateVector>,
    pub active: Vec<bool>,
    /// Particles retired because a Bulirsch-Stoer encounter step failed to
    /// converge (`p9_core`'s "unresolved encounters").
    pub bs_failures: usize,
    /// Whether particle `k` was retired as unresolved (cleared when the slot
    /// is reused).
    pub unresolved: Vec<bool>,
    backward: bool,
    config: SimConfig,
    forces: Vec<ExtraForce>,
}

fn reversed(state: &StateVector) -> StateVector {
    StateVector::new(state.pos, -state.vel)
}

impl System {
    /// `bodies` are forward-time heliocentric states at the start epoch;
    /// `particles` are forward-time heliocentric elements.
    pub fn new(
        mut bodies: Vec<MassiveBody>,
        particles: &[OrbitalElements],
        backward: bool,
        dt_days: f64,
        sun_radius_au: f64,
        forces: Vec<ExtraForce>,
    ) -> Self {
        if backward {
            for body in &mut bodies {
                body.state = reversed(&body.state);
            }
        }
        let mut system = Self {
            bodies,
            particles: vec![StateVector::zero(); particles.len()],
            active: vec![true; particles.len()],
            bs_failures: 0,
            unresolved: vec![false; particles.len()],
            backward,
            config: sim_config(dt_days, sun_radius_au),
            forces,
        };
        for (k, el) in particles.iter().enumerate() {
            system.set_particle(k, el);
        }
        system
    }

    /// Advance `n_steps` hybrid steps.
    pub fn advance(&mut self, n_steps: usize) {
        for _ in 0..n_steps {
            let report = hybrid_step_with_forces(
                &mut self.bodies,
                &mut self.particles,
                &mut self.active,
                self.config.dt,
                &self.config,
                &self.forces,
            );
            for encounter in &report.unresolved {
                self.unresolved[encounter.particle_index] = true;
                self.bs_failures += 1;
            }
        }
    }

    /// Forward-time heliocentric osculating elements of particle `k`.
    pub fn elements(&self, k: usize) -> OrbitalElements {
        let state = if self.backward {
            reversed(&self.particles[k])
        } else {
            self.particles[k]
        };
        cartesian_to_elements(&state, GM_SUN)
    }

    /// Forward-time heliocentric osculating elements of body `j`.
    pub fn body_elements(&self, j: usize) -> OrbitalElements {
        let body = &self.bodies[j];
        let state = if self.backward {
            reversed(&body.state)
        } else {
            body.state
        };
        cartesian_to_elements(&state, GM_SUN + body.gm)
    }

    /// Heliocentric distance of particle `k` (AU).
    pub fn distance(&self, k: usize) -> f64 {
        self.particles[k].pos.norm()
    }

    /// (Re)place particle `k` on the given forward-time elements and activate it.
    pub fn set_particle(&mut self, k: usize, el: &OrbitalElements) {
        let state = elements_to_cartesian(el, GM_SUN);
        self.particles[k] = if self.backward {
            reversed(&state)
        } else {
            state
        };
        self.active[k] = true;
        self.unresolved[k] = false;
    }
}

/// Run `f(0..n)` on at most `threads` worker threads and return the results in
/// index order. Each ensemble run splits into independent sub-simulations (the
/// paper ran S1 as 62 sub-processes), so this is all the parallelism needed.
pub fn parallel_map<T, F>(n: usize, threads: usize, f: F) -> Vec<T>
where
    T: Send,
    F: Fn(usize) -> T + Sync,
{
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<(usize, T)>> = Mutex::new(Vec::with_capacity(n));
    thread::scope(|scope| {
        for _ in 0..threads.clamp(1, n.max(1)) {
            scope.spawn(|| loop {
                let k = next.fetch_add(1, Ordering::Relaxed);
                if k >= n {
                    break;
                }
                let value = f(k);
                out.lock().expect("worker panicked").push((k, value));
            });
        }
    });
    let mut out = out.into_inner().expect("worker panicked");
    out.sort_by_key(|(k, _)| *k);
    out.into_iter().map(|(_, value)| value).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::published::TIME_STEP_DAYS;
    use p9_core::constants::{DEG2RAD, JUPITER_PERIOD_DAYS, TWO_PI};

    #[test]
    fn output_interval_is_a_whole_number_of_steps() {
        assert_eq!(steps_per_output(TIME_STEP_DAYS), 36_525);
    }

    #[test]
    fn jupiter_advances_by_the_right_phase_to_the_table1_epoch() {
        // 6255.5 days is 1.444 Jupiter periods: the mean longitude must have
        // advanced by 0.444 of a turn (to a few degrees; the osculating
        // period wobbles with Saturn).
        let start = giant_planets_j2000();
        let end = planets_at_table1_epoch();
        let lon = |b: &MassiveBody| b.state.pos.y.atan2(b.state.pos.x);
        let advance = (lon(&end[0]) - lon(&start[0])).rem_euclid(TWO_PI);
        let expected =
            (TWO_PI * (TABLE1_EPOCH_JED - J2000_JD) / JUPITER_PERIOD_DAYS).rem_euclid(TWO_PI);
        // True longitude differs from mean longitude by up to 2e = 5.5 deg.
        assert!(
            (advance - expected).abs() < 8.0 * DEG2RAD,
            "advance {advance:.3} rad vs {expected:.3} rad"
        );
        for (a, b) in start.iter().zip(&end) {
            let r0 = a.state.pos.norm();
            let r1 = b.state.pos.norm();
            assert!((r1 / r0 - 1.0).abs() < 0.15, "{} moved radially", a.name);
        }
    }

    #[test]
    fn backward_system_reports_forward_elements() {
        let el = OrbitalElements {
            a: 40.0,
            e: 0.2,
            i: 163.0 * DEG2RAD,
            omega_big: 1.0,
            omega: 2.0,
            mean_anomaly: 0.5,
        };
        let system = System::new(giant_planets_j2000(), &[el], true, 100.0, 0.005, vec![]);
        let back = system.elements(0);
        assert!((back.a - el.a).abs() < 1e-9);
        assert!((back.i - el.i).abs() < 1e-12);
        assert!((back.omega_big - el.omega_big).abs() < 1e-9);
        assert!((back.mean_anomaly - el.mean_anomaly).abs() < 1e-9);
    }

    #[test]
    fn inner_planet_j2_is_of_order_1e_minus_6() {
        // Earth 1.52e-6, Venus 6.4e-7, Mars 3.7e-7, Mercury 1.2e-8.
        let j2 = inner_planet_j2();
        assert!((j2 / 2.55e-6 - 1.0).abs() < 0.01, "J2 = {j2:e}");
    }

    #[test]
    fn parallel_map_keeps_index_order() {
        let out = parallel_map(17, 4, |k| k * k);
        assert_eq!(out, (0..17).map(|k| k * k).collect::<Vec<_>>());
    }
}
