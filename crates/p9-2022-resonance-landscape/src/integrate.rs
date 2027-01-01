//! Integration of Table 1's orbits under the Sun and the four giant planets.

use crate::phase::{PhaseHistory, Resonance, K_MAX};
use crate::sample::Tno;
use nalgebra::Vector3;
use p9_core::analysis::stats::normal_quantile;
use p9_core::constants::{GM_SUN, J2000, NEPTUNE_PERIOD_DAYS, RAD2DEG, YEAR_DAYS};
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

/// One perihelion passage of a clone.
struct Passage {
    clone: usize,
    /// Barycentric semi-major axis (AU).
    a: f64,
    /// Longitude ahead of Neptune (deg).
    psi_deg: f64,
    /// Time since the clone's previous passage, in Neptune periods.
    neptune_revs: f64,
    /// Time since the start (days).
    t: f64,
}

/// Integrate clones of `tno` that differ only in semi-major axis, all starting
/// at the observed perihelion passage. `visit` sees every passage, the starting
/// one included, and returns whether to keep following that clone.
fn integrate(tno: &Tno, axes: &[f64], mut visit: impl FnMut(Passage) -> bool) {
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
    let start = tno.varpi_deg() - neptune_longitude_deg(&planets);
    let mut active: Vec<bool> = axes
        .iter()
        .enumerate()
        .map(|(clone, &a)| {
            visit(Passage {
                clone,
                a,
                psi_deg: start.rem_euclid(360.0),
                neptune_revs: 0.0,
                t: 0.0,
            })
        })
        .collect();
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
            if el.a <= 0.0 {
                active[j] = false;
                continue;
            }
            // Step back to the moment of perihelion.
            let anomaly = (el.mean_anomaly * RAD2DEG + 180.0).rem_euclid(360.0) - 180.0;
            let lag = anomaly / (el.mean_motion(gm) * RAD2DEG);
            let neptune = neptune_longitude_deg(&planets) - 360.0 * lag / NEPTUNE_PERIOD_DAYS;
            let psi = ((el.omega_big + el.omega) * RAD2DEG - neptune).rem_euclid(360.0);
            active[j] = visit(Passage {
                clone: j,
                a: el.a,
                psi_deg: psi,
                neptune_revs: (t - lag - last_t[j]) / NEPTUNE_PERIOD_DAYS,
                t: t - lag,
            });
            last_t[j] = t - lag;
        }
    }
}

/// Follow clones until each has either swept through every phase, wandered 30
/// AU from its start, or completed `cycles` resonant cycles.
fn hold_resonance(tno: &Tno, axes: &[f64], cycles: usize) -> Vec<Option<Resonance>> {
    let mut history = vec![PhaseHistory::default(); axes.len()];
    let mut result = vec![None; axes.len()];
    integrate(tno, axes, |p| {
        let (h, found) = (&mut history[p.clone], &mut result[p.clone]);
        h.record(p.psi_deg, p.neptune_revs);
        if (p.a - axes[p.clone]).abs() > 30.0 {
            return false;
        }
        *found = (h.orbits() > 0).then(|| h.resonance(cycles)).flatten();
        found.is_none() && h.may_librate() && h.orbits() < cycles * K_MAX
    });
    result
}

/// Distribution of psi over all perihelion passages within `span_yr`, in one
/// degree bins summing to 1, for `count` clones drawn at even quantiles of the
/// Gaussian uncertainty in a.
pub fn phase_distribution(tno: &Tno, count: usize, span_yr: f64) -> Vec<f64> {
    let axes: Vec<f64> = (0..count)
        .map(|i| tno.a + tno.sigma_a * normal_quantile((i as f64 + 0.5) / count as f64))
        .collect();
    let per_batch: Vec<Vec<f64>> = axes
        .par_chunks(BATCH)
        .map(|axes| {
            let mut bins = vec![0.0; 360];
            integrate(tno, axes, |p| {
                bins[(p.psi_deg as usize).min(359)] += 1.0;
                p.t < span_yr * YEAR_DAYS
            });
            bins
        })
        .collect();
    let total: f64 = per_batch.iter().flatten().sum();
    (0..360)
        .map(|b| per_batch.iter().map(|bins| bins[b]).sum::<f64>() / total)
        .collect()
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
                    let found = hold_resonance(tno, axes, cycles);
                    axes.iter().copied().zip(found).collect::<Vec<_>>()
                })
                .collect()
        })
        .collect()
}
