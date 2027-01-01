//! N-body validation of the analytic diffusion model (M4).
//!
//! Integrates test particles with Neptune on a circular orbit using the
//! p9-core Wisdom-Holman integrator and feeds the resulting a(t) series into
//! the MSD diffusion estimator, so the analytic
//! `p9_core::analysis::resonance::neptune_diffusion_coefficient` is checked against real dynamics
//! instead of against itself (the previous "validation" set
//! `d_measured = d_analytical` and asserted ratio ≈ 1).
//!
//! Reduced scale by default (few particles, ~1 Myr); the full-scale
//! comparison lives behind `#[ignore]`.

use nalgebra::Vector3;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

use p9_core::constants::{A_NEPTUNE_AU, DEG2RAD, GM_NEPTUNE, GM_SUN, MASS_NEPTUNE_SOLAR, TWO_PI};
use p9_core::integrator::whm::WhmIntegrator;
use p9_core::types::{cartesian_to_elements, MassiveBody, OrbitalElements, SimConfig, StateVector};

/// Neptune as a massive body on a circular, planar orbit at a_N.
pub fn neptune_circular() -> MassiveBody {
    let v = ((GM_SUN + GM_NEPTUNE) / A_NEPTUNE_AU).sqrt();
    MassiveBody {
        name: "Neptune".to_string(),
        gm: GM_NEPTUNE,
        mass: MASS_NEPTUNE_SOLAR,
        state: StateVector::new(
            Vector3::new(A_NEPTUNE_AU, 0.0, 0.0),
            Vector3::new(0.0, v, 0.0),
        ),
        radius_au: 1.655e-4,
    }
}

/// Integrate `n_particles` test particles started at (a0, q0) with random
/// phases under Sun + Neptune, recording a(t) every `snapshot_every` steps.
///
/// Returns one a(t) series per particle (truncated if the particle is
/// removed). Seeded and deterministic.
pub fn neptune_scattering_series(
    a0: f64,
    q0: f64,
    n_particles: usize,
    t_total_days: f64,
    dt_days: f64,
    snapshot_every: usize,
    seed: u64,
) -> Vec<Vec<f64>> {
    let mut rng = StdRng::seed_from_u64(seed);
    let e0 = 1.0 - q0 / a0;

    let particles: Vec<StateVector> = (0..n_particles)
        .map(|_| {
            let elem = OrbitalElements {
                a: a0,
                e: e0,
                i: rng.gen_range(0.0..5.0) * DEG2RAD,
                omega: rng.gen_range(0.0..TWO_PI),
                omega_big: rng.gen_range(0.0..TWO_PI),
                mean_anomaly: rng.gen_range(0.0..TWO_PI),
            };
            elem.to_state_vector(GM_SUN)
        })
        .collect();
    semi_major_axis_series(particles, t_total_days, dt_days, snapshot_every)
}

/// As [`neptune_scattering_series`], but in the paper's own setup for its
/// numerical checks (Section 3.3): the circular *planar* restricted
/// three-body problem. Particles start at (a0, q0) in Neptune's plane with
/// random argument of perihelion and mean anomaly.
pub fn planar_scattering_series(
    a0: f64,
    q0: f64,
    n_particles: usize,
    t_total_days: f64,
    dt_days: f64,
    snapshot_every: usize,
    seed: u64,
) -> Vec<Vec<f64>> {
    let mut rng = StdRng::seed_from_u64(seed);
    let e0 = 1.0 - q0 / a0;
    let particles: Vec<StateVector> = (0..n_particles)
        .map(|_| {
            OrbitalElements {
                a: a0,
                e: e0,
                i: 0.0,
                omega: rng.gen_range(0.0..TWO_PI),
                omega_big: 0.0,
                mean_anomaly: rng.gen_range(0.0..TWO_PI),
            }
            .to_state_vector(GM_SUN)
        })
        .collect();
    semi_major_axis_series(particles, t_total_days, dt_days, snapshot_every)
}

/// Single-orbit kicks, the paper's check of its diffusion step (Section 3.5):
/// `n_particles` planar Sun + Neptune + particle runs with perihelion `q0`,
/// semi-major axis uniform in [`a_lo`, `a_hi`], started at aphelion with a
/// random argument of perihelion (so a random Neptune phase at perihelion),
/// each integrated for one orbital period of its initial orbit. Returns the
/// aphelion-to-aphelion change in semi-major axis of each particle (AU).
pub fn single_orbit_kicks(
    q0: f64,
    a_lo: f64,
    a_hi: f64,
    n_particles: usize,
    dt_days: f64,
    seed: u64,
) -> Vec<f64> {
    let mut rng = StdRng::seed_from_u64(seed);
    let start: Vec<OrbitalElements> = (0..n_particles)
        .map(|_| {
            let a = rng.gen_range(a_lo..a_hi);
            OrbitalElements {
                a,
                e: 1.0 - q0 / a,
                i: 0.0,
                omega: rng.gen_range(0.0..TWO_PI),
                omega_big: 0.0,
                mean_anomaly: std::f64::consts::PI,
            }
        })
        .collect();
    // One period of each particle's initial orbit, in steps.
    let period_steps: Vec<usize> = start
        .iter()
        .map(|el| (TWO_PI * (el.a.powi(3) / GM_SUN).sqrt() / dt_days).round() as usize)
        .collect();
    let n_steps = period_steps.iter().copied().max().unwrap_or(0);

    let mut particles: Vec<StateVector> =
        start.iter().map(|el| el.to_state_vector(GM_SUN)).collect();
    let mut active = vec![true; n_particles];
    let mut bodies = vec![neptune_circular()];
    let config = scattering_config(n_steps as f64 * dt_days, dt_days);
    let integrator = WhmIntegrator::new();
    let mut kicks = vec![f64::NAN; n_particles];
    for step in 1..=n_steps {
        integrator.step(&mut bodies, &mut particles, &mut active, dt_days, &config);
        for (k, p) in particles.iter().enumerate() {
            if period_steps[k] == step && active[k] {
                kicks[k] = cartesian_to_elements(p, GM_SUN).a - start[k].a;
            }
        }
    }
    kicks
}

/// Simulation settings shared by the scattering experiments.
fn scattering_config(t_total_days: f64, dt_days: f64) -> SimConfig {
    SimConfig {
        dt: dt_days,
        t_start: 0.0,
        t_end: t_total_days,
        removal_inner_au: 1.0,
        removal_outer_au: 1.0e5,
        snapshot_interval_days: f64::INFINITY,
        hybrid_changeover_hill: 3.0,
        bs_epsilon: 1e-11,
    }
}

/// Integrate `particles` under Sun + circular Neptune, recording each
/// particle's a(t) every `snapshot_every` steps (truncated once it is
/// removed or unbound).
fn semi_major_axis_series(
    mut particles: Vec<StateVector>,
    t_total_days: f64,
    dt_days: f64,
    snapshot_every: usize,
) -> Vec<Vec<f64>> {
    let n_particles = particles.len();
    let mut active = vec![true; n_particles];
    let mut bodies = vec![neptune_circular()];
    let config = scattering_config(t_total_days, dt_days);
    let integrator = WhmIntegrator::new();

    let n_steps = (t_total_days / dt_days).round() as usize;
    let mut series: Vec<Vec<f64>> = particles
        .iter()
        .map(|p| vec![cartesian_to_elements(p, GM_SUN).a])
        .collect();

    for step in 0..n_steps {
        integrator.step(&mut bodies, &mut particles, &mut active, dt_days, &config);
        if (step + 1) % snapshot_every == 0 {
            for (k, p) in particles.iter().enumerate() {
                if active[k] {
                    let elem = cartesian_to_elements(p, GM_SUN);
                    if elem.e < 1.0 && elem.a > 0.0 {
                        series[k].push(elem.a);
                    } else {
                        active[k] = false;
                    }
                }
            }
        }
    }

    series
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::diffusion::{measure_diffusion, measurement_from_ensemble};
    use p9_core::constants::YEAR_DAYS;

    /// Reduced-scale check: real Neptune scattering at (a, q) = (250, 33) AU
    /// produces measurable semi-major-axis spreading, and the MSD estimator
    /// agrees with the analytic D_a(q) at the order-of-magnitude level the
    /// paper claims for its diffusion model.
    #[test]
    fn test_nbody_diffusion_vs_analytic_reduced() {
        let dt = 2500.0; // days; Neptune period / dt ≈ 24 steps/orbit
        let t_total = 1.0e6 * YEAR_DAYS; // 1 Myr
        let snapshot_every = 40; // every ~274 yr
        let ensemble = neptune_scattering_series(250.0, 33.0, 8, t_total, dt, snapshot_every, 11);

        let dt_yr = dt * snapshot_every as f64 / YEAR_DAYS;
        let m = measurement_from_ensemble(250.0, 33.0, &ensemble, dt_yr)
            .expect("ensemble long enough to fit");
        assert!(m.d_measured > 0.0, "no diffusion measured");
        let ratio = m.d_measured / m.d_analytical;
        assert!(
            (0.02..50.0).contains(&ratio),
            "D_measured/D_analytic = {ratio:.3} (measured {:.3e}, analytic {:.3e})",
            m.d_measured,
            m.d_analytical
        );
    }

    /// Reduced single-orbit kick check at the paper's q = 35 AU, a ≈ 500 AU:
    /// every particle completes its orbit, and the mean |Δa| is of the size
    /// of the resonance half-width (the paper's 2.32 AU, theory 2.26 AU),
    /// within a factor of two at this small sample.
    #[test]
    fn test_single_orbit_kicks_reduced() {
        let kicks = single_orbit_kicks(35.0, 495.0, 505.0, 40, 2500.0, 5);
        assert!(kicks.iter().all(|k| k.is_finite()));
        let mean_abs = kicks.iter().map(|k| k.abs()).sum::<f64>() / kicks.len() as f64;
        assert!(
            (1.1..4.6).contains(&mean_abs),
            "mean |Δa| = {mean_abs:.2} AU"
        );
    }

    /// The 2500-day step (the paper's MEGNO maps used about 10 yr) resolves
    /// the perihelion kick: 500 single-orbit kicks at q = 35 AU agree with a
    /// 250-day run to 0.1% in mean |Δa| and RMS (measured: 2.0642 / 3.8393 AU
    /// against 2.0643 / 3.8393 AU).
    #[test]
    #[ignore = "ten single-orbit runs' worth at a fine step, about 10 s"]
    fn test_single_orbit_kicks_converged_in_dt() {
        let stats = |dt: f64| {
            let k = single_orbit_kicks(35.0, 495.0, 505.0, 500, dt, 2021);
            let n = k.len() as f64;
            (
                k.iter().map(|x| x.abs()).sum::<f64>() / n,
                (k.iter().map(|x| x * x).sum::<f64>() / n).sqrt(),
            )
        };
        let (m_coarse, r_coarse) = stats(2500.0);
        let (m_fine, r_fine) = stats(250.0);
        assert!(
            (m_coarse / m_fine - 1.0).abs() < 1e-3,
            "{m_coarse} vs {m_fine}"
        );
        assert!(
            (r_coarse / r_fine - 1.0).abs() < 1e-3,
            "{r_coarse} vs {r_fine}"
        );
    }

    /// The planar ensemble starts every particle at (a0, q0) in Neptune's
    /// plane.
    #[test]
    fn test_planar_series_start() {
        let series = planar_scattering_series(500.0, 35.0, 3, 0.0, 2500.0, 40, 1);
        for s in &series {
            assert_eq!(s.len(), 1);
            assert!((s[0] - 500.0).abs() < 1e-6);
        }
    }

    /// High-q control: at q = 42 AU (above the chaotic boundary at this a)
    /// the measured spreading must be far smaller than at q = 33 AU.
    #[test]
    fn test_nbody_diffusion_suppressed_at_high_q() {
        let dt = 2500.0;
        let t_total = 5.0e5 * YEAR_DAYS;
        let low_q = neptune_scattering_series(250.0, 33.0, 6, t_total, dt, 40, 13);
        let high_q = neptune_scattering_series(250.0, 42.0, 6, t_total, dt, 40, 13);

        let dt_yr = dt * 40.0 / YEAR_DAYS;
        let d_low = measure_diffusion(&low_q, dt_yr).unwrap().d;
        let d_high = measure_diffusion(&high_q, dt_yr).unwrap().d;
        assert!(
            d_low > 10.0 * d_high,
            "expected strong q suppression: D(33) = {d_low:.3e}, D(42) = {d_high:.3e}"
        );
    }

    /// Full-scale comparison (16 particles, 4 Myr): D within one dex of the
    /// analytic coefficient. Slow — run with `cargo test -- --ignored`.
    #[test]
    #[ignore]
    fn test_nbody_diffusion_vs_analytic_full() {
        let dt = 2500.0;
        let t_total = 4.0e6 * YEAR_DAYS;
        let ensemble = neptune_scattering_series(250.0, 33.0, 16, t_total, dt, 40, 17);
        let dt_yr = dt * 40.0 / YEAR_DAYS;
        let m = measurement_from_ensemble(250.0, 33.0, &ensemble, dt_yr).unwrap();
        let ratio = m.d_measured / m.d_analytical;
        assert!(
            (0.1..10.0).contains(&ratio),
            "D_measured/D_analytic = {ratio:.3}"
        );
    }
}
