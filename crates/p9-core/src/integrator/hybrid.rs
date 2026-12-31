//! Mercury6-style hybrid integrator (Chambers 1999).
//!
//! Uses the Wisdom-Holman splitting for the majority of particles, switching
//! to Bulirsch-Stoer for any particle predicted to pass near a planet during
//! the step.
//!
//! The planet force on each particle is partitioned with the Chambers
//! changeover function K(d) so that no force is double-counted:
//!
//! - the **kick** stage applies `K(d) * F_direct` plus the full indirect
//!   (heliocentric-frame) term,
//! - the **drift** stage of an encountering particle integrates
//!   Sun + `(1 - K(d)) * F_direct` with Bulirsch-Stoer, Kepler-drifting the
//!   planets to each substep epoch.
//!
//! Far from planets K = 1 and the scheme reduces to plain WHM; deep inside an
//! encounter K = 0 and the BS step carries the full planet force.
//!
//! Encounter detection uses the predicted minimum separation over the whole
//! step [t, t+dt] (linear relative motion), not just the step start, so a
//! particle cannot cross a Hill sphere entirely between checks.
//!
//! The changeover radius is `changeover * r_Hill` with
//! r_Hill = r_planet * (m_planet / 3 M_sun)^(1/3), changeover typically 3.0.
//!
//! Note: this driver uses the heliocentric-velocity splitting (kick includes
//! the indirect term), not the democratic-heliocentric scheme of
//! `WhmIntegrator`; for encounter work the BS accuracy dominates the error
//! budget.
//!
//! Reference: Chambers (1999), "A hybrid symplectic integrator..."

use nalgebra::Vector3;

use crate::constants::GM_SUN;
use crate::forces::{total_extra_acceleration, ExtraForce};
use crate::integrator::bulirsch_stoer::{self, changeover_k};
use crate::integrator::kepler_step::kepler_drift;
use crate::integrator::kick;
use crate::types::{MassiveBody, SimConfig, StateVector};

/// Changeover radius (AU) for each body: `changeover * r_Hill`.
pub fn changeover_radii(bodies: &[MassiveBody], changeover_hill: f64) -> Vec<f64> {
    bodies
        .iter()
        .map(|body| {
            let r_planet = body.state.pos.norm();
            changeover_hill * r_planet * (body.mass / 3.0).cbrt()
        })
        .collect()
}

/// Predicted minimum particle-body separation over [0, dt] assuming linear
/// relative motion: min over s of |dr0 + s*dv0|, s clamped to [0, dt].
fn min_separation(particle: &StateVector, body: &MassiveBody, dt: f64) -> f64 {
    let dr = particle.pos - body.state.pos;
    let dv = particle.vel - body.state.vel;
    let dv2 = dv.norm_squared();
    let s = if dv2 > 1e-30 {
        (-dr.dot(&dv) / dv2).clamp(0.0, dt)
    } else {
        0.0
    };
    (dr + s * dv).norm()
}

/// Determine which particles need Bulirsch-Stoer integration this step.
///
/// A particle is flagged when its predicted minimum separation from any body
/// over [t, t+dt] (linear relative motion) falls inside that body's
/// changeover radius. Sampling only the step start would let particles cross
/// the encounter sphere entirely between checks.
///
/// Returns a boolean mask (true = needs BS).
pub fn find_close_encounters(
    particles: &[StateVector],
    active: &[bool],
    bodies: &[MassiveBody],
    r_crit: &[f64],
    dt: f64,
) -> Vec<bool> {
    let mut needs_bs = vec![false; particles.len()];

    for (i, particle) in particles.iter().enumerate() {
        if !active[i] {
            continue;
        }
        for (body, &rc) in bodies.iter().zip(r_crit) {
            if min_separation(particle, body, dt) < rc {
                needs_bs[i] = true;
                break;
            }
        }
    }

    needs_bs
}

/// Kick stage for particles with the Chambers force partition: each body
/// contributes `K(d) * direct + indirect`. Far from every body this is the
/// standard full perturbation kick.
fn kick_particles_changeover(
    particles: &mut [StateVector],
    active: &[bool],
    bodies: &[MassiveBody],
    r_crit: &[f64],
    dt: f64,
) {
    for (i, particle) in particles.iter_mut().enumerate() {
        if !active[i] {
            continue;
        }
        let mut accel = Vector3::zeros();
        for (body, &rc) in bodies.iter().zip(r_crit) {
            let dr = particle.pos - body.state.pos;
            let dr_mag = dr.norm();
            let rp = body.state.pos.norm();
            if dr_mag > 1e-30 {
                accel -= changeover_k(dr_mag, rc) * body.gm * dr / dr_mag.powi(3);
            }
            if rp > 1e-30 {
                // Indirect term: always full weight (frame correction, not a
                // particle-planet interaction).
                accel -= body.gm * body.state.pos / rp.powi(3);
            }
        }
        particle.vel += dt * accel;
    }
}

/// A numerically unresolved particle, at its last accepted step-start state.
#[derive(Debug, Clone, Copy)]
pub struct UnresolvedEncounter {
    pub particle_index: usize,
    pub last_state: StateVector,
}

/// Physical distance boundary crossed by an accepted trajectory.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RemovalBoundary {
    Inner,
    Outer,
}

#[derive(Debug, Clone, Copy)]
pub struct BoundaryRemoval {
    pub particle_index: usize,
    pub boundary: RemovalBoundary,
}

/// Retirement reasons for this step. Indices refer to the input particle slice.
/// Caller-specific collision tests remain physical removals in that caller;
/// a failed numerical encounter must never be inferred to be a collision.
#[derive(Debug, Default)]
pub struct HybridStepReport {
    pub unresolved: Vec<UnresolvedEncounter>,
    pub boundary_removals: Vec<BoundaryRemoval>,
}

/// Perform one hybrid step: WHM for most particles, BS for close encounters.
///
/// Returns unresolved encounters separately from physical boundary removals.
/// Failed particles are deactivated before the second kick; their unresolved
/// trajectories are not accepted or repeatedly retried on later steps.
pub fn hybrid_step(
    bodies: &mut [MassiveBody],
    particles: &mut [StateVector],
    active: &mut [bool],
    dt: f64,
    config: &SimConfig,
) -> HybridStepReport {
    hybrid_step_with_forces(bodies, particles, active, dt, config, &[])
}

/// Timestep sanity for the WHM stage, enforced in ALL build profiles (the
/// WHM-internal check is debug-only): a caller stepping Jupiter directly at
/// dt = 300 d would otherwise get quietly wrong secular evolution in
/// release builds.
fn assert_timestep_resolves_orbits(bodies: &[MassiveBody], dt: f64) {
    if let Err(msg) = crate::integrator::whm::validate_timestep(bodies, dt) {
        panic!("hybrid_step: {msg}");
    }
}

/// [`hybrid_step`] with extra kick-stage accelerations (e.g.
/// [`ExtraForce::J2Jsu`], the averaged J+S+U quadrupole), applied to bodies
/// and non-encounter particles in both dt/2 kicks exactly as
/// `WhmIntegrator::with_extra_forces` does. Particles inside the BS
/// changeover get the direct planet forces from the BS integration itself;
/// the smooth extra field still applies to them through the kicks (it varies
/// on solar-system scales, not encounter scales).
pub fn hybrid_step_with_forces(
    bodies: &mut [MassiveBody],
    particles: &mut [StateVector],
    active: &mut [bool],
    dt: f64,
    config: &SimConfig,
    extra_forces: &[ExtraForce],
) -> HybridStepReport {
    assert_timestep_resolves_orbits(bodies, dt);
    let half_dt = 0.5 * dt;

    let apply_extra =
        |bodies: &mut [MassiveBody], particles: &mut [StateVector], active: &[bool], dt: f64| {
            if extra_forces.is_empty() {
                return;
            }
            for body in bodies.iter_mut() {
                body.state.vel += dt * total_extra_acceleration(extra_forces, &body.state.pos);
            }
            for (k, particle) in particles.iter_mut().enumerate() {
                if active[k] {
                    particle.vel += dt * total_extra_acceleration(extra_forces, &particle.pos);
                }
            }
        };

    // Changeover radii and encounter mask, evaluated at the step start with
    // predicted minimum separations over [t, t+dt].
    let r_crit = changeover_radii(bodies, config.hybrid_changeover_hill);
    let needs_bs = find_close_encounters(particles, active, bodies, &r_crit, dt);
    // Preserve accepted states only for encounter candidates. Failed drifts
    // restore these states, rather than exposing a half-kicked velocity.
    let encounter_starts: Vec<_> = particles
        .iter()
        .enumerate()
        .filter(|(i, _)| needs_bs[*i])
        .map(|(i, p)| (i, *p))
        .collect();

    // === KICK dt/2 ===
    kick::kick_bodies(bodies, half_dt);
    kick_particles_changeover(particles, active, bodies, &r_crit, half_dt);
    apply_extra(bodies, particles, active, half_dt);

    // Snapshot body states for the BS force evaluation (BS drifts them to the
    // substep epochs internally).
    let bodies_at_start: Vec<MassiveBody> = bodies.to_vec();

    // === DRIFT dt ===
    // Bodies always use Kepler drift
    for body in bodies.iter_mut() {
        let gm_total = GM_SUN + body.gm;
        body.state = kepler_drift(&body.state, dt, gm_total);
    }

    // Particles: Kepler for most, BS (with the complementary force share and
    // moving planets) for close encounters.
    let mut report = HybridStepReport::default();
    for (i, particle) in particles.iter_mut().enumerate() {
        if !active[i] {
            continue;
        }

        if needs_bs[i] {
            let (new_state, converged) =
                bulirsch_stoer::bs_step(particle, &bodies_at_start, &r_crit, dt, config.bs_epsilon);
            if !converged {
                let last_state = encounter_starts
                    .iter()
                    .find(|(j, _)| *j == i)
                    .expect("encounter start saved")
                    .1;
                report.unresolved.push(UnresolvedEncounter {
                    particle_index: i,
                    last_state,
                });
                *particle = last_state;
                active[i] = false;
                continue;
            }
            *particle = new_state;
        } else {
            *particle = kepler_drift(particle, dt, GM_SUN);
        }
    }

    // === KICK dt/2 ===
    kick::kick_bodies(bodies, half_dt);
    kick_particles_changeover(particles, active, bodies, &r_crit, half_dt);
    apply_extra(bodies, particles, active, half_dt);

    // === BOUNDARY CHECK ===
    for (i, particle) in particles.iter().enumerate() {
        if !active[i] {
            continue;
        }
        let r = particle.pos.norm();
        let boundary = if r < config.removal_inner_au {
            Some(RemovalBoundary::Inner)
        } else if r > config.removal_outer_au {
            Some(RemovalBoundary::Outer)
        } else {
            None
        };
        if let Some(boundary) = boundary {
            active[i] = false;
            report.boundary_removals.push(BoundaryRemoval {
                particle_index: i,
                boundary,
            });
        }
    }

    report
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    fn test_config(dt: f64) -> SimConfig {
        SimConfig {
            dt,
            t_start: 0.0,
            t_end: 1e8,
            removal_inner_au: 0.01,
            removal_outer_au: 1e6,
            snapshot_interval_days: 1e8,
            hybrid_changeover_hill: 3.0,
            bs_epsilon: 1e-12,
        }
    }

    fn jupiter() -> MassiveBody {
        let gm = 1e-3 * GM_SUN;
        let a = 5.2;
        let v = (GM_SUN / a).sqrt();
        MassiveBody {
            name: "Jupiter".to_string(),
            gm,
            mass: gm / GM_SUN,
            state: StateVector::new(Vector3::new(a, 0.0, 0.0), Vector3::new(0.0, v, 0.0)),
            radius_au: 4.78e-4,
        }
    }

    #[test]
    fn test_encounter_detected_mid_step() {
        // Particle currently outside the changeover sphere but crossing it
        // during the step: the start-only check would miss this.
        let jup = jupiter();
        let r_crit = changeover_radii(std::slice::from_ref(&jup), 3.0);
        assert!(r_crit[0] > 1.0 && r_crit[0] < 1.2, "r_crit = {}", r_crit[0]);

        let dt = 300.0;
        // 3 AU "below" Jupiter, closing at 0.02 AU/day relative: passes
        // within ~0 AU mid-step.
        let particle = StateVector::new(
            Vector3::new(5.2, -3.0, 0.0),
            jup.state.vel + Vector3::new(0.0, 0.02, 0.0),
        );

        let flagged = find_close_encounters(
            &[particle],
            &[true],
            std::slice::from_ref(&jup),
            &r_crit,
            dt,
        );
        assert!(flagged[0], "mid-step crossing must be flagged");

        // Start-distance check alone would say "no encounter":
        let d_start = (particle.pos - jup.state.pos).norm();
        assert!(d_start > r_crit[0]);
    }

    #[test]
    fn test_hybrid_matches_kepler_far_from_planets() {
        // A distant particle (no encounter) must follow its Kepler orbit.
        let mut bodies = vec![jupiter()];
        let a = 60.0;
        let v = (GM_SUN / a).sqrt();
        let p0 = StateVector::new(Vector3::new(a, 0.0, 0.0), Vector3::new(0.0, v, 0.0));
        let mut particles = vec![p0];
        let mut active = vec![true];
        let config = test_config(100.0);

        for _ in 0..100 {
            let failed = hybrid_step(&mut bodies, &mut particles, &mut active, config.dt, &config);
            assert!(failed.unresolved.is_empty());
        }

        // Compare against pure Kepler + Jupiter perturbation: at 60 AU the
        // perturbation is tiny, so the orbit radius is preserved well.
        let r = particles[0].pos.norm();
        assert_relative_eq!(r, a, epsilon = 0.05);
    }

    #[test]
    fn test_hybrid_energy_through_encounter() {
        // Particle on an orbit crossing Jupiter's: total (Sun + Jupiter)
        // specific energy in the rotating-free frame is not conserved, but
        // the Jacobi-like sanity check is that the integration neither blows
        // up nor silently fails.
        let mut bodies = vec![jupiter()];
        // Eccentric orbit with perihelion near Jupiter's orbit
        let q = 5.0;
        let a = 20.0;
        let v_peri = (GM_SUN * (2.0 / q - 1.0 / a)).sqrt();
        let p0 = StateVector::new(Vector3::new(q, 0.0, 0.0), Vector3::new(0.0, v_peri, 0.0));
        let mut particles = vec![p0];
        let mut active = vec![true];
        let config = test_config(150.0);

        let mut total_failed = 0;
        for _ in 0..500 {
            total_failed +=
                hybrid_step(&mut bodies, &mut particles, &mut active, config.dt, &config)
                    .unresolved
                    .len();
        }
        assert_eq!(total_failed, 0, "BS should converge through encounters");
        assert!(active[0], "particle should survive");
        let r = particles[0].pos.norm();
        assert!(r.is_finite() && r > 0.1 && r < 1e4, "r = {r}");
    }

    #[test]
    fn physical_boundaries_are_distinct_from_unresolved_encounters() {
        let mut particles: Vec<_> = [0.5, 1.5, 3.0]
            .iter()
            .map(|&r| {
                StateVector::new(
                    Vector3::new(r, 0.0, 0.0),
                    Vector3::new(0.0, (GM_SUN / r).sqrt(), 0.0),
                )
            })
            .collect();
        let mut active = vec![true; 3];
        let mut config = test_config(1.0);
        config.removal_inner_au = 1.0;
        config.removal_outer_au = 2.0;
        let report = hybrid_step(&mut [], &mut particles, &mut active, 1.0, &config);
        assert!(report.unresolved.is_empty());
        assert_eq!(report.boundary_removals.len(), 2);
        assert_eq!(report.boundary_removals[0].particle_index, 0);
        assert_eq!(report.boundary_removals[0].boundary, RemovalBoundary::Inner);
        assert_eq!(report.boundary_removals[1].particle_index, 2);
        assert_eq!(report.boundary_removals[1].boundary, RemovalBoundary::Outer);
        assert_eq!(active, vec![false, true, false]);
    }

    #[test]
    fn failed_encounter_is_deactivated_before_the_next_step() {
        use crate::initial_conditions::planets::giant_planets_j2000;
        // First failed encounter captured from radial-distribution's 144-body
        // disk, seed 1, Galaxy run (182.625 d, 3 Hill radii, epsilon 1e-10).
        // One particle and the four planet states suffice to reproduce it.
        let mut bodies = giant_planets_j2000();
        let states = [
            (
                [-4.208764732362579, -3.509335691715049, 0.16344311366589936],
                [
                    0.00446023982753158,
                    -0.00558965639129621,
                    -4.403666926235852e-5,
                ],
            ),
            (
                [-8.718846753950158, -3.9506814424073617, 0.20929394386416633],
                [
                    0.0024068508452707604,
                    -0.005012310727545046,
                    -0.00010789159288821961,
                ],
            ),
            (
                [5.13474440961492, 16.20935705009683, -0.12812556752733165],
                [
                    -0.003973137428723322,
                    0.0012385167547290105,
                    3.340511829159014e-5,
                ],
            ),
            (
                [21.957785202948823, 9.43261545984119, -0.7477722352413685],
                [
                    -0.0013942545345984343,
                    0.003228548401036176,
                    -3.070827530595797e-5,
                ],
            ),
        ];
        for (body, (pos, vel)) in bodies.iter_mut().zip(states) {
            body.state = StateVector::new(Vector3::from(pos), Vector3::from(vel));
        }
        let p = StateVector::new(
            Vector3::new(-4.240470482410701, -3.487783591837897, 0.1634460071617082),
            Vector3::new(
                0.007362653028476767,
                -0.007700514854632221,
                -0.0008036524932379855,
            ),
        );
        let mut particles = vec![p];
        let mut active = vec![true];
        let mut config = test_config(182.625);
        // Force rejection with zero tolerance (the acceptance test is strict
        // less-than); even a rounded-to-zero error cannot pass. The real
        // captured encounter can now converge with deeper subdivision.
        config.bs_epsilon = 0.0;
        let report = hybrid_step(&mut bodies, &mut particles, &mut active, config.dt, &config);
        assert_eq!(report.unresolved.len(), 1);
        assert!(report.boundary_removals.is_empty());
        assert_eq!(report.unresolved[0].particle_index, 0);
        assert_eq!(report.unresolved[0].last_state.pos, p.pos);
        assert_eq!(report.unresolved[0].last_state.vel, p.vel);
        assert_eq!(particles[0].pos, p.pos);
        assert_eq!(particles[0].vel, p.vel);
        assert!(
            !active[0],
            "an unconverged trajectory must not remain active"
        );
        let rejected = particles[0];
        assert_eq!(
            hybrid_step(&mut bodies, &mut particles, &mut active, config.dt, &config)
                .unresolved
                .len(),
            0
        );
        assert_eq!(particles[0].pos, rejected.pos);
        assert_eq!(particles[0].vel, rejected.vel);
    }

    #[test]
    #[should_panic(expected = "hybrid_step")]
    fn hybrid_step_rejects_unresolvable_timestep() {
        // Jupiter direct at dt = 300 d (needs <~ 215 d) must panic in every
        // build profile, not silently corrupt the secular evolution.
        let mut bodies = vec![crate::initial_conditions::planets::jupiter_j2000()];
        let mut particles: Vec<StateVector> = vec![];
        let mut active: Vec<bool> = vec![];
        let config = test_config(300.0);
        hybrid_step(&mut bodies, &mut particles, &mut active, 300.0, &config);
    }
}
