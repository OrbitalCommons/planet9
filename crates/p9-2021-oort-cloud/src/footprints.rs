//! Direct, reduced-population experiment for the observable in BB21 Fig. 5.
//!
//! Neptune and P9 are integrated directly, JSU through core's J2/J4 field,
//! with the Galactic vertical tide. No mass/time boost is applied. The IOC
//! starts from an explicitly synthetic cloud, not the unpublished cluster
//! snapshots; field-star encounters are omitted. Neither limitation is cured
//! by running for the paper's 4.5 Gyr. Footprints are correlated time samples,
//! not independent bodies: retain per-body counts and never use their total
//! as the independent sample size.
use p9_core::analysis::circular::wrap_to_pi;
use p9_core::constants::{GM_SUN, GYR_DAYS, YEAR_DAYS};
use p9_core::forces::ExtraForce;
use p9_core::initial_conditions::planets::neptune_only_j2000;
use p9_core::integrator::hybrid::hybrid_step_with_forces;
use p9_core::types::{cartesian_to_elements, OrbitalElements, P9Params, SimConfig};
use rand::{Rng, SeedableRng};
use rand_distr::StandardNormal;
use serde::{Deserialize, Serialize};
use std::f64::consts::{PI, TAU};

use crate::oort_cloud::{generate_ioc_population, OortCloudConfig};

/// BB21 Section IV/Fig. 5: equal-time footprints after 2 Gyr, a>250 AU,
/// 40<q<100 AU, i<40 degrees. The paper evolves for 4.5 Gyr.
pub const PAPER_DURATION_GYR: f64 = 4.5;
pub const PAPER_MIN_TIME_GYR: f64 = 2.0;
pub const A_MIN_AU: f64 = 250.;
pub const Q_MIN_AU: f64 = 40.;
pub const Q_MAX_AU: f64 = 100.;
pub const I_MAX_DEG: f64 = 40.;
pub const HIST_BINS: usize = 36;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DirectConfig {
    pub p9: P9Params,
    pub n_particles: usize,
    pub seed: u64,
    pub duration_gyr: f64,
    pub dt_days: f64,
    /// Our output cadence, not a cadence printed by the paper.
    pub sample_myr: f64,
    pub threads: usize,
}
impl Default for DirectConfig {
    fn default() -> Self {
        Self {
            p9: P9Params::revised_2019(),
            n_particles: 96,
            seed: 42,
            duration_gyr: PAPER_DURATION_GYR,
            dt_days: 3000.,
            sample_myr: 5.,
            threads: 6,
        }
    }
}

/// True for the paper's orbital cuts; the time cut is applied separately.
pub fn observable(e: &OrbitalElements) -> bool {
    let q = e.a * (1. - e.e);
    e.a > A_MIN_AU
        && (0.0..1.0).contains(&e.e)
        && q > Q_MIN_AU
        && q < Q_MAX_AU
        && e.i >= 0.
        && e.i.to_degrees() < I_MAX_DEG
}

#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq)]
pub struct ParticleFootprints {
    pub observable_samples: usize,
    pub anti_aligned_samples: usize,
}
impl ParticleFootprints {
    /// Equal-time sample, counted only after the paper's temporal cut.
    pub fn observe(&mut self, e: &OrbitalElements, time_gyr: f64, p9_varpi: f64) -> Option<f64> {
        if !time_gyr.is_finite()
            || !p9_varpi.is_finite()
            || !e.longitude_of_perihelion().is_finite()
            || time_gyr <= PAPER_MIN_TIME_GYR
            || !observable(e)
        {
            return None;
        }
        let d = wrap_to_pi(e.longitude_of_perihelion() - p9_varpi);
        self.observable_samples += 1;
        self.anti_aligned_samples += usize::from(wrap_to_pi(d - PI).abs() <= PI / 2.);
        Some(d)
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DirectRun {
    pub config: DirectConfig,
    pub cohort: String,
    pub elapsed_seconds: f64,
    pub integrated_gyr: f64,
    pub initial: Vec<OrbitalElements>,
    pub final_elements: Vec<Option<OrbitalElements>>,
    pub particles: Vec<ParticleFootprints>,
    pub times_gyr: Vec<f64>,
    /// Count meeting orbital cuts at each output time, including before 2 Gyr.
    pub n_observable: Vec<usize>,
    /// Histogram over only the late-time footprints, on [-pi,pi).
    pub varpi_histogram: Vec<usize>,
    pub unresolved: usize,
    pub boundary_removed: usize,
}
impl DirectRun {
    pub fn footprint_count(&self) -> usize {
        self.particles.iter().map(|p| p.observable_samples).sum()
    }
    pub fn distinct_observable(&self) -> usize {
        self.particles
            .iter()
            .filter(|p| p.observable_samples > 0)
            .count()
    }
    pub fn anti_aligned_fraction(&self) -> Option<f64> {
        let n = self.footprint_count();
        (n > 0).then(|| {
            self.particles
                .iter()
                .map(|p| p.anti_aligned_samples)
                .sum::<usize>() as f64
                / n as f64
        })
    }
}

/// Synthetic IOC versus the paper's uniform scattered-disk starting ranges.
/// These are independent runs (fixed seed), not conditioned on surviving.
pub fn initial_population(config: &DirectConfig, disk: bool) -> Vec<OrbitalElements> {
    let mut rng = rand::rngs::StdRng::seed_from_u64(config.seed);
    if !disk {
        return generate_ioc_population(
            &OortCloudConfig {
                n_particles: config.n_particles,
                ..OortCloudConfig::nominal()
            },
            &mut rng,
        );
    }
    // BB21 Section IV: a100..800, q30..100, half-Gaussian i with sigma15 deg.
    (0..config.n_particles)
        .map(|_| {
            let a = rng.gen_range(100.0..800.0);
            let q = rng.gen_range(30.0..100.0);
            let normal: f64 = rng.sample(StandardNormal);
            OrbitalElements {
                a,
                e: 1. - q / a,
                i: normal.abs() * 15_f64.to_radians(),
                omega: rng.gen_range(0.0..TAU),
                omega_big: rng.gen_range(0.0..TAU),
                mean_anomaly: rng.gen_range(0.0..TAU),
            }
        })
        .collect()
}

/// Integrate independent chunks without changing a body's trajectory when the
/// thread count changes. `progress` reports the first chunk's physical time;
/// completion is returned only after every chunk has finished.
pub fn integrate_population<F: Fn(f64) + Sync>(
    initial: &[OrbitalElements],
    config: &DirectConfig,
    cohort: &str,
    progress: F,
) -> DirectRun {
    assert!(!initial.is_empty() && initial.len() == config.n_particles && config.threads > 0);
    assert!(config.duration_gyr > 0. && config.dt_days > 0. && config.sample_myr > 0.);
    let n_steps = (config.duration_gyr * GYR_DAYS / config.dt_days).round() as usize;
    let stride = (config.sample_myr * 1e6 * YEAR_DAYS / config.dt_days)
        .round()
        .max(1.) as usize;
    let sample_steps: Vec<usize> = (stride..=n_steps).step_by(stride).collect();
    let times: Vec<_> = sample_steps
        .iter()
        .map(|&n| n as f64 * config.dt_days / GYR_DAYS)
        .collect();
    let sim = SimConfig {
        dt: config.dt_days,
        removal_inner_au: 2.,
        removal_outer_au: 2e5,
        ..SimConfig::standard_4gyr()
    };
    let forces = [ExtraForce::J2Jsu, ExtraForce::GalacticTide];
    let start = std::time::Instant::now();
    let chunk_size = initial.len().div_ceil(config.threads);
    let chunks = std::thread::scope(|scope| {
        let handles: Vec<_> = initial
            .chunks(chunk_size)
            .enumerate()
            .map(|(chunk_id, chunk)| {
                let (sample_steps, times, sim, forces, progress) =
                    (&sample_steps, &times, &sim, &forces, &progress);
                scope.spawn(move || {
                    let mut bodies = neptune_only_j2000();
                    bodies.push(config.p9.to_body());
                    let mut states: Vec<_> =
                        chunk.iter().map(|e| e.to_state_vector(GM_SUN)).collect();
                    let mut active = vec![true; chunk.len()];
                    let mut counts = vec![ParticleFootprints::default(); chunk.len()];
                    let mut observable_counts = vec![0; times.len()];
                    let mut hist = vec![0; HIST_BINS];
                    let (mut unresolved, mut removed, mut next) = (0, 0, 0);
                    for step in 1..=n_steps {
                        let r = hybrid_step_with_forces(
                            &mut bodies,
                            &mut states,
                            &mut active,
                            config.dt_days,
                            sim,
                            forces,
                        );
                        unresolved += r.unresolved.len();
                        removed += r.boundary_removals.len();
                        if next < sample_steps.len() && step == sample_steps[next] {
                            let p9_varpi = cartesian_to_elements(&bodies[1].state, GM_SUN)
                                .longitude_of_perihelion();
                            for ((state, on), count) in states.iter().zip(&active).zip(&mut counts)
                            {
                                if !on {
                                    continue;
                                }
                                let e = cartesian_to_elements(state, GM_SUN);
                                observable_counts[next] += usize::from(observable(&e));
                                if let Some(d) = count.observe(&e, times[next], p9_varpi) {
                                    let bin = (((d + PI) / TAU * HIST_BINS as f64) as usize)
                                        .min(HIST_BINS - 1);
                                    hist[bin] += 1;
                                }
                            }
                            if chunk_id == 0 && next % 20 == 0 {
                                progress(times[next]);
                            }
                            next += 1;
                            if active.iter().all(|on| !*on) {
                                break;
                            }
                        }
                    }
                    let final_elements: Vec<_> = states
                        .iter()
                        .zip(active)
                        .map(|(s, on)| on.then(|| cartesian_to_elements(s, GM_SUN)))
                        .collect();
                    (
                        counts,
                        observable_counts,
                        hist,
                        unresolved,
                        removed,
                        final_elements,
                    )
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("integration thread failed"))
            .collect::<Vec<_>>()
    });
    let mut result = DirectRun {
        config: config.clone(),
        cohort: cohort.to_string(),
        elapsed_seconds: start.elapsed().as_secs_f64(),
        integrated_gyr: n_steps as f64 * config.dt_days / GYR_DAYS,
        initial: initial.to_vec(),
        final_elements: Vec::new(),
        particles: Vec::new(),
        times_gyr: times,
        n_observable: vec![0; sample_steps.len()],
        varpi_histogram: vec![0; HIST_BINS],
        unresolved: 0,
        boundary_removed: 0,
    };
    for (counts, observed, hist, unresolved, removed, end) in chunks {
        result.particles.extend(counts);
        result.final_elements.extend(end);
        for (sum, n) in result.n_observable.iter_mut().zip(observed) {
            *sum += n;
        }
        for (sum, n) in result.varpi_histogram.iter_mut().zip(hist) {
            *sum += n;
        }
        result.unresolved += unresolved;
        result.boundary_removed += removed;
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    fn orbit() -> OrbitalElements {
        OrbitalElements {
            a: 500.,
            e: 0.9,
            i: 0.1,
            omega: PI,
            omega_big: 0.,
            mean_anomaly: 0.,
        }
    }
    #[test]
    fn strict_observable_cuts_and_time_window() {
        let e = orbit();
        let mut p = ParticleFootprints::default();
        assert!(p.observe(&e, 2., 0.).is_none());
        assert!(p.observe(&e, 2.1, 0.).is_some());
        assert_eq!(p.anti_aligned_samples, 1);
        let mut aligned = e;
        aligned.omega = 0.;
        p.observe(&aligned, 3., 0.);
        assert_eq!(p.observable_samples, 2);
        assert_eq!(p.anti_aligned_samples, 1);
        for invalid in [
            OrbitalElements {
                a: 250.,
                e: 0.8,
                ..e
            },
            OrbitalElements {
                i: 40_f64.to_radians(),
                ..e
            },
            OrbitalElements { e: 0.99, ..e },
            OrbitalElements { e: 0.5, ..e },
        ] {
            assert!(!observable(&invalid));
        }
    }
    #[test]
    fn time_samples_are_not_counted_as_independent_bodies() {
        let mut p = ParticleFootprints::default();
        for t in [2.1, 2.2, 2.3] {
            p.observe(&orbit(), t, 0.);
        }
        assert_eq!(p.observable_samples, 3);
        assert_eq!(p.anti_aligned_samples, 3);
    }
    #[test]
    fn parallel_chunks_preserve_states_and_accounting() {
        let c = DirectConfig {
            n_particles: 12,
            duration_gyr: 0.00001,
            sample_myr: 0.001,
            threads: 1,
            ..DirectConfig::default()
        };
        let initial = initial_population(&c, true);
        let one = integrate_population(&initial, &c, "disk", |_| {});
        let two = integrate_population(&initial, &DirectConfig { threads: 2, ..c }, "disk", |_| {});
        assert_eq!(
            serde_json::to_value(&one.final_elements).unwrap(),
            serde_json::to_value(&two.final_elements).unwrap()
        );
        assert_eq!(one.n_observable, two.n_observable);
        assert_eq!(one.particles, two.particles);
        assert_eq!(one.footprint_count(), 0);
        assert_eq!(one.anti_aligned_fraction(), None);
        assert_eq!(one.unresolved, 0);
        assert_eq!(one.boundary_removed, 0);
    }
}
