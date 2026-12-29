//! Integration of Table 1's orbits under the Sun and the four giant planets.

use crate::phase::{PhaseHistory, Resonance, K_MAX};
use crate::sample::Tno;
use nalgebra::Vector3;
use p9_core::constants::{GM_SUN, J2000, NEPTUNE_PERIOD_DAYS, RAD2DEG};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::integrator::whm::WhmIntegrator;
use p9_core::types::{
    cartesian_to_elements, elements_to_cartesian, MassiveBody, SimConfig, StateVector,
};
use rayon::prelude::*;

/// Time step (days), 1/21 of Jupiter's period.
pub const DT_DAYS: f64 = 200.0;
const NEPTUNE: usize = 3;
/// Clones integrated together, sharing one set of planets.
const BATCH: usize = 8;

/// GM of the Sun and giant planets together.
fn total_gm(planets: &[MassiveBody]) -> f64 {
    GM_SUN + planets.iter().map(|p| p.gm).sum::<f64>()
}

/// The Sun's barycentric state.
fn sun_state(planets: &[MassiveBody]) -> StateVector {
    let total = total_gm(planets);
    let weigh = |f: fn(&StateVector) -> Vector3<f64>| {
        -planets
            .iter()
            .map(|p| f(&p.state) * p.gm)
            .sum::<Vector3<f64>>()
            / total
    };
    StateVector::new(weigh(|s| s.pos), weigh(|s| s.vel))
}

/// The giant planets at `jd`, integrated from J2000.
pub fn planets_at(jd: f64) -> Vec<MassiveBody> {
    let mut planets = giant_planets_j2000();
    let span = jd - J2000;
    let steps = (span.abs() / DT_DAYS).ceil().max(1.0);
    let (whm, config) = (WhmIntegrator::new(), SimConfig::standard_4gyr());
    for _ in 0..steps as usize {
        whm.step(&mut planets, &mut [], &mut [], span / steps, &config);
    }
    planets
}

/// Neptune's barycentric mean longitude (deg).
pub fn neptune_longitude_deg(planets: &[MassiveBody]) -> f64 {
    let sun = sun_state(planets);
    let s = &planets[NEPTUNE].state;
    let el = cartesian_to_elements(
        &StateVector::new(s.pos + sun.pos, s.vel + sun.vel),
        total_gm(planets),
    );
    ((el.omega_big + el.omega + el.mean_anomaly) * RAD2DEG).rem_euclid(360.0)
}

/// Integrate clones of `tno` that differ only in semi-major axis, all starting
/// at the observed perihelion passage, until each has either swept through
/// every phase or completed `cycles` resonant cycles.
fn integrate(tno: &Tno, axes: &[f64], cycles: usize) -> Vec<Option<Resonance>> {
    let mut planets = planets_at(tno.t_peri_jd);
    let gm = total_gm(&planets);
    let sun = sun_state(&planets);
    let mut particles: Vec<StateVector> = axes
        .iter()
        .map(|&a| {
            let s = elements_to_cartesian(&tno.at_perihelion(a), gm);
            StateVector::new(s.pos - sun.pos, s.vel - sun.vel)
        })
        .collect();
    let mut active = vec![true; axes.len()];
    let mut result = vec![None; axes.len()];
    let start = tno.varpi_deg() - neptune_longitude_deg(&planets);
    let mut history = vec![PhaseHistory::default(); axes.len()];
    history.iter_mut().for_each(|h| h.record(start, 0.0));
    let mut last_t = vec![0.0; axes.len()];
    // At exact perihelion r.v = 0; treat the start as outbound.
    let mut inbound = vec![false; axes.len()];

    let (whm, config) = (WhmIntegrator::new(), SimConfig::standard_4gyr());
    let mut t = 0.0;
    while active.iter().any(|&on| on) {
        whm.step(&mut planets, &mut particles, &mut active, DT_DAYS, &config);
        t += DT_DAYS;
        for j in 0..particles.len() {
            if !active[j] {
                continue;
            }
            let was_inbound = inbound[j];
            // The Sun's reflex motion can flip the sign of r.v near aphelion, and
            // splits the barycentric and heliocentric perihelia by a few steps,
            // so arm only inside 2 q and well after the last passage.
            let s = &particles[j];
            inbound[j] = s.pos.dot(&s.vel) < 0.0
                && s.pos.norm() < 2.0 * tno.q
                && t - last_t[j] > NEPTUNE_PERIOD_DAYS;
            if !was_inbound || inbound[j] {
                continue;
            }
            let sun = sun_state(&planets);
            let s = StateVector::new(particles[j].pos + sun.pos, particles[j].vel + sun.vel);
            let el = cartesian_to_elements(&s, gm);
            if el.a <= 0.0 || (el.a - axes[j]).abs() > 30.0 {
                active[j] = false;
                continue;
            }
            // Step back to the moment of perihelion.
            let anomaly = (el.mean_anomaly * RAD2DEG + 180.0).rem_euclid(360.0) - 180.0;
            let lag = anomaly / (el.mean_motion(gm) * RAD2DEG);
            let neptune = neptune_longitude_deg(&planets) - 360.0 * lag / NEPTUNE_PERIOD_DAYS;
            let psi = ((el.omega_big + el.omega) * RAD2DEG - neptune).rem_euclid(360.0);
            history[j].record(psi, (t - lag - last_t[j]) / NEPTUNE_PERIOD_DAYS);
            last_t[j] = t - lag;

            result[j] = history[j].resonance(cycles);
            active[j] = result[j].is_none()
                && history[j].may_librate()
                && history[j].orbits() < cycles * K_MAX;
        }
    }
    result
}

/// Semi-major axes of `count` clones spread evenly over `a +/- n_sigma sigma`.
pub fn clone_axes(tno: &Tno, n_sigma: f64, count: usize) -> Vec<f64> {
    (0..count)
        .map(|i| tno.a + n_sigma * tno.sigma_a * (2.0 * i as f64 / (count - 1) as f64 - 1.0))
        .collect()
}

/// For every object, the resonance (if any) that each clone holds for
/// `cycles` cycles.
pub fn survey(
    objects: &[Tno],
    n_sigma: f64,
    count: usize,
    cycles: usize,
) -> Vec<Vec<(f64, Option<Resonance>)>> {
    objects
        .par_iter()
        .map(|tno| {
            clone_axes(tno, n_sigma, count)
                .par_chunks(BATCH)
                .flat_map_iter(|axes| {
                    let found = integrate(tno, axes, cycles);
                    axes.iter().copied().zip(found).collect::<Vec<_>>()
                })
                .collect()
        })
        .collect()
}
