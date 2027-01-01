//! Neptune scattering experiments (Khain, Becker & Adams 2020, Sect. 3.2).
//!
//! The paper's setup: `mercury6` with active Jupiter, Saturn, Uranus and
//! Neptune and no Planet Nine; one hundred test particles per (a, q) pair,
//! every angular element (inclination, node, argument of perihelion) zero,
//! mean anomalies varied. After five hundred orbits it reports the spread
//!
//!   Δa/a = (1/a) √( (1/N) Σ (a_i(t) − a_i(0))² ),
//!
//! plotted against a in Fig. 6 and quoted in the text as 0.008 for
//! a = 500 AU, q = 50 AU.
//!
//! Here the same experiment runs on the p9-core Wisdom-Holman integrator
//! (heliocentric ecliptic J2000 giant-planet states, the particles in the
//! ecliptic). The paper does not say how the mean anomalies were varied or at
//! which epoch the planets started; the particles take evenly spaced mean
//! anomalies and the planets their J2000 states.

use nalgebra::Vector3;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use p9_core::constants::{GM_SUN, TWO_PI};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::integrator::whm::WhmIntegrator;
use p9_core::types::{cartesian_to_elements, MassiveBody, OrbitalElements, SimConfig, StateVector};

/// Particles integrated together in one simulation. Test particles do not
/// act on the planets, so every chunk sees the same planetary motion and the
/// result does not depend on the chunking or the thread count.
const CHUNK: usize = 10;

/// One scattering experiment: the semi-major-axis change of each particle
/// after `n_orbits` orbital periods of the initial orbit.
///
/// Two readings of a, because the paper does not say which it used:
/// barycentric osculating elements (about the Sun + giant-planet
/// barycentre, with the total mass) and heliocentric ones (about the Sun,
/// with the Sun's mass, as `mercury6` writes by default). For a = 500 AU the
/// heliocentric a of a body near perihelion moves by tens of AU as the Sun
/// circles the barycentre, so the two differ by far more than the
/// scattering signal.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ScatteringRun {
    pub a0_au: f64,
    pub q0_au: f64,
    pub n_orbits: f64,
    pub dt_days: f64,
    /// Barycentric a_i(t) − a_i(0) for each particle still bound and inside
    /// the integration domain at the end (AU).
    pub delta_a_au: Vec<f64>,
    /// The same particles' heliocentric a_i(t) − a_i(0) (AU).
    pub delta_a_helio_au: Vec<f64>,
    /// Particles removed or unbound before the end.
    pub n_removed: usize,
}

/// Barycentric and heliocentric osculating semi-major axes of a test
/// particle given in heliocentric coordinates, with the giant planets
/// `bodies` (heliocentric) defining the barycentre.
pub fn semi_major_axes(p: &StateVector, bodies: &[MassiveBody]) -> (f64, f64) {
    let gm_planets: f64 = bodies.iter().map(|b| b.gm).sum();
    let gm_total = GM_SUN + gm_planets;
    let r_bary = bodies
        .iter()
        .map(|b| b.gm * b.state.pos)
        .sum::<Vector3<f64>>()
        / gm_total;
    let v_bary = bodies
        .iter()
        .map(|b| b.gm * b.state.vel)
        .sum::<Vector3<f64>>()
        / gm_total;
    let bary = StateVector::new(p.pos - r_bary, p.vel - v_bary);
    (
        cartesian_to_elements(&bary, gm_total).a,
        cartesian_to_elements(p, GM_SUN).a,
    )
}

impl ScatteringRun {
    /// The paper's spread, √⟨(a_i(t) − a_i(0))²⟩ / a, over the surviving
    /// particles.
    pub fn relative_spread(&self) -> f64 {
        relative_spread(&self.delta_a_au, self.a0_au)
    }

    /// The same spread from heliocentric semi-major axes.
    pub fn relative_spread_helio(&self) -> f64 {
        relative_spread(&self.delta_a_helio_au, self.a0_au)
    }
}

/// √⟨Δa²⟩ / a0 of a set of semi-major-axis changes.
pub fn relative_spread(delta_a: &[f64], a0: f64) -> f64 {
    let n = delta_a.len() as f64;
    (delta_a.iter().map(|d| d * d).sum::<f64>() / n).sqrt() / a0
}

/// Run the experiment: `n_particles` test particles at (a0, q0), all angles
/// zero and mean anomalies evenly spaced over the circle, under the four
/// giant planets for `n_orbits` periods of the initial orbit.
pub fn neptune_scattering(
    a0: f64,
    q0: f64,
    n_particles: usize,
    n_orbits: f64,
    dt_days: f64,
) -> ScatteringRun {
    let period_days = TWO_PI * (a0.powi(3) / GM_SUN).sqrt();
    let t_total = n_orbits * period_days;
    let n_steps = (t_total / dt_days).round() as usize;
    let start: Vec<StateVector> = (0..n_particles)
        .map(|k| {
            OrbitalElements {
                a: a0,
                e: 1.0 - q0 / a0,
                i: 0.0,
                omega: 0.0,
                omega_big: 0.0,
                mean_anomaly: TWO_PI * k as f64 / n_particles as f64,
            }
            .to_state_vector(GM_SUN)
        })
        .collect();
    let config = SimConfig {
        dt: dt_days,
        t_start: 0.0,
        t_end: t_total,
        removal_inner_au: 1.0,
        removal_outer_au: 1.0e5,
        snapshot_interval_days: f64::INFINITY,
        hybrid_changeover_hill: 3.0,
        bs_epsilon: 1e-11,
    };

    let finals: Vec<Option<(f64, f64)>> = start
        .par_chunks(CHUNK)
        .map(|chunk| {
            let mut particles = chunk.to_vec();
            let mut active = vec![true; particles.len()];
            let mut bodies = giant_planets_j2000();
            let mut integrator = WhmIntegrator::new();
            integrator.parallel = false;
            for _ in 0..n_steps {
                integrator.step(&mut bodies, &mut particles, &mut active, dt_days, &config);
            }
            particles
                .iter()
                .zip(&active)
                .map(|(p, &on)| {
                    let (bary, helio) = semi_major_axes(p, &bodies);
                    (on && bary > 0.0 && helio > 0.0).then_some((bary, helio))
                })
                .collect::<Vec<_>>()
        })
        .flatten()
        .collect();

    let planets0 = giant_planets_j2000();
    let (mut delta_a_au, mut delta_a_helio_au) = (Vec::new(), Vec::new());
    for (s, f) in start.iter().zip(&finals) {
        if let Some((bary, helio)) = f {
            let (bary0, helio0) = semi_major_axes(s, &planets0);
            delta_a_au.push(bary - bary0);
            delta_a_helio_au.push(helio - helio0);
        }
    }
    ScatteringRun {
        a0_au: a0,
        q0_au: q0,
        n_orbits,
        dt_days,
        n_removed: n_particles - delta_a_au.len(),
        delta_a_au,
        delta_a_helio_au,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spread_of_known_changes() {
        // √((3² + 4²)/2) / 500
        let s = relative_spread(&[3.0, -4.0], 500.0);
        assert!((s - (12.5_f64).sqrt() / 500.0).abs() < 1e-15);
    }

    /// A few orbits at the paper's a = 500 AU, q = 50 AU: nobody is lost and
    /// the barycentric spread is already nonzero but below the paper's
    /// 500-orbit value, while the heliocentric one is dominated by the Sun's
    /// motion about the barycentre (measured 0.00087 against 0.036).
    #[test]
    fn short_run_spreads_a_little() {
        let run = neptune_scattering(500.0, 50.0, 10, 3.0, 200.0);
        assert_eq!(run.n_removed, 0);
        let s = run.relative_spread();
        assert!(s > 0.0 && s < 0.008, "spread after 3 orbits = {s:.5}");
        assert!(run.relative_spread_helio() > 10.0 * s);
    }
}
