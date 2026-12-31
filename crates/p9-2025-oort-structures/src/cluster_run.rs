//! Reduced "Extended N" / "Compact N" experiment (Sect. 2.2, 3.1.2, 3.2.2):
//! a Solar System analogue (Sun, four giant planets, test-particle disk)
//! carried through 100 Myr of stellar encounters.
//!
//! The encounter histories are the statistical stand-ins of
//! [`crate::cluster`], not the paper's NBODY6++GPU histories.
//!
//! # Integrator
//!
//! `p9_core`'s [`hybrid_step`] (Wisdom–Holman with a Bulirsch–Stoer
//! changeover inside three Hill radii of a planet) advances the planets and
//! particles; the paper uses IAS15. The stars follow their two-body
//! hyperbolae about the Sun and act on planets and particles alike through
//! symmetric velocity kicks (direct pull plus the Sun's recoil) wrapped
//! around every step, while they are inside [`ACTIVE_RADIUS_AU`].
//!
//! The step is 200 days, subdivided in two cases. While a star is close
//! enough to move more than [`STAR_STEP_FRACTION`] of its distance in a
//! step, the step is halved until it does not. And `hybrid_step` panics if
//! the step exceeds a twentieth of any planet's osculating period, which
//! happens once a close passage (or the planet scattering that follows one)
//! has shrunk a planet's orbit. Each step is therefore checked with
//! `validate_timestep` first and taken in halves where needed, up to
//! [`MAX_PLANET_HALVINGS`] deep; a system that needs more is halted
//! ([`Evolved::halted_myr`]).
//!
//! Limits of the scheme: the stars do not feel the planets; a star whose
//! passage is under way at `t = 0` or at the end acts for only the part of
//! it inside the run; a star passing within a fraction of an au of a
//! particle gives it one coarse kick rather than a resolved deflection; and
//! Wisdom–Holman does not resolve close encounters between planets, so the
//! later evolution of a system whose planets have been put on crossing
//! orbits is indicative only.
//!
//! # Bookkeeping
//!
//! A particle is **ejected** once it is farther than [`ACTIVE_RADIUS_AU`]
//! from the Sun with positive energy, or farther than [`STRIP_RADIUS_AU`] at
//! all; its `v∞` is taken at that moment. A particle within
//! [`COLLISION_RADIUS_AU`] of the Sun is removed by the integrator and
//! counted as **collided**. A particle that `hybrid_step` drops because its
//! close encounter with a planet did not converge is **unresolved**: it is
//! counted as neither bound nor ejected. Orbits of the survivors are
//! osculating elements about the barycentre of the Sun and planets.

use nalgebra::Vector3;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;

use p9_core::constants::{GM_SUN, KMS_TO_AUDAY, YEAR_DAYS};
use p9_core::integrator::hybrid::hybrid_step;
use p9_core::integrator::whm::validate_timestep;
use p9_core::types::{cartesian_to_elements, MassiveBody, OrbitalElements, SimConfig, StateVector};

use crate::cluster::{sample_history, Passage, ACTIVE_RADIUS_AU, DURATION_MYR};
use crate::flyby::{worker_pool, COLLISION_RADIUS_AU};
use crate::planets::{barycentre, planet_orbit, Model};

/// Bound or not, a particle this far from the Sun belongs to the cluster
/// [au] (0.5 pc, the Hill-sphere limit the paper quotes for the Oort cloud).
pub const STRIP_RADIUS_AU: f64 = 1.0e5;

/// A planet counts as lost if it is unbound or its semimajor axis has
/// changed by more than this fraction.
pub const PLANET_LOST_DA: f64 = 0.1;

/// A step is subdivided until no star moves by more than this fraction of
/// its distance from the Sun within it.
pub const STAR_STEP_FRACTION: f64 = 0.05;
/// Most subdivisions a close star can ask for (200 d / 64 ≈ 3 d).
pub const MAX_STAR_SUBSTEPS: usize = 64;
/// Most halvings of a step the planets can ask for. `hybrid_step` refuses a
/// step longer than a twentieth of any planet's orbital period; when a
/// planet's orbit has shrunk the step is halved, and halved again, to keep
/// going. A system needing more than this (a planet inside about 2 au) is
/// no longer the Solar System analogue and is halted where it stands.
pub const MAX_PLANET_HALVINGS: u32 = 2;

/// Numerical settings.
#[derive(Debug, Clone, Copy)]
pub struct Settings {
    /// Step [days].
    pub dt_days: f64,
    /// Run length [Myr].
    pub duration_myr: f64,
}

impl Settings {
    /// 100 Myr at 200 days per step (21.7 steps per orbit of the present
    /// Jupiter, 23.6 for the Compact one).
    pub fn paper() -> Self {
        Self {
            dt_days: 200.0,
            duration_myr: DURATION_MYR,
        }
    }
}

/// What became of one particle.
#[derive(Debug, Clone, Copy)]
pub enum Fate {
    /// Still bound at the end, with its barycentric orbit.
    Bound(OrbitalElements),
    /// Unbound: speed at infinity [km/s] and time of removal [Myr].
    Ejected { v_inf_kms: f64, t_myr: f64 },
    /// Removed within [`COLLISION_RADIUS_AU`] of the Sun.
    Collided,
    /// Dropped by `hybrid_step` during a close encounter with a planet that
    /// its Bulirsch–Stoer integration could not resolve. Neither bound nor
    /// ejected: the particle's later path is not known.
    Unresolved,
}

/// One system after its run.
#[derive(Debug, Clone)]
pub struct SystemOutcome {
    /// Radius of the system in the cluster [pc].
    pub r_cluster_pc: f64,
    /// The encounter history that was applied.
    pub passages: Vec<Passage>,
    /// The planets at the start.
    pub planets_start: Vec<MassiveBody>,
    /// Particle fates, final planets and integrator diagnostics.
    pub evolved: Evolved,
}

impl SystemOutcome {
    /// Fraction of this system's particles that were ejected.
    pub fn ejected_fraction(&self) -> f64 {
        let fates = &self.evolved.fates;
        let n = fates
            .iter()
            .filter(|f| matches!(f, Fate::Ejected { .. }))
            .count();
        n as f64 / fates.len() as f64
    }

    /// Closest pericentre of the history [au] (`∞` if there was none).
    pub fn closest_passage_au(&self) -> f64 {
        self.passages
            .iter()
            .map(|p| p.q_au)
            .fold(f64::INFINITY, f64::min)
    }

    /// Planets that are unbound or whose semimajor axis moved by more than
    /// [`PLANET_LOST_DA`].
    pub fn planets_lost(&self) -> usize {
        self.planets_start
            .iter()
            .zip(&self.evolved.planets)
            .filter(|(start, end)| {
                let (a0, _) = planet_orbit(start);
                let (a1, _) = planet_orbit(end);
                !(a1 > 0.0 && (a1 / a0 - 1.0).abs() < PLANET_LOST_DA)
            })
            .count()
    }

    /// Largest final planetary eccentricity.
    pub fn max_planet_eccentricity(&self) -> f64 {
        self.evolved
            .planets
            .iter()
            .map(|b| planet_orbit(b).1)
            .fold(0.0, f64::max)
    }
}

/// The stars inside [`ACTIVE_RADIUS_AU`] at a given time, found without
/// scanning the whole history at every step.
struct Sky<'a> {
    passages: &'a [Passage],
    /// Passage indices by the time they enter.
    by_entry: Vec<usize>,
    next: usize,
    present: Vec<usize>,
}

impl<'a> Sky<'a> {
    fn new(passages: &'a [Passage]) -> Self {
        let mut by_entry: Vec<usize> = (0..passages.len()).collect();
        by_entry.sort_by(|&i, &j| {
            passages[i]
                .window_days()
                .0
                .total_cmp(&passages[j].window_days().0)
        });
        Self {
            passages,
            by_entry,
            next: 0,
            present: Vec::new(),
        }
    }

    /// `(GM, heliocentric state)` of every star present at `t_days`. Times
    /// must not decrease from call to call.
    fn stars(&mut self, t_days: f64) -> Vec<(f64, StateVector)> {
        while let Some(&i) = self.by_entry.get(self.next) {
            if self.passages[i].window_days().0 >= t_days {
                break;
            }
            self.present.push(i);
            self.next += 1;
        }
        let passages = self.passages;
        self.present
            .retain(|&i| passages[i].window_days().1 > t_days);
        self.present
            .iter()
            .map(|&i| (passages[i].gm(), passages[i].state(t_days)))
            .collect()
    }
}

/// Acceleration of the passing stars at heliocentric `pos`: direct pull plus
/// the Sun's recoil.
fn star_acceleration(stars: &[(f64, StateVector)], pos: &Vector3<f64>) -> Vector3<f64> {
    let mut acc = Vector3::zeros();
    for (gm, star) in stars {
        let d = pos - star.pos;
        acc -= (d / d.norm().powi(3) + star.pos / star.pos.norm().powi(3)) * *gm;
    }
    acc
}

fn star_kick(
    stars: &[(f64, StateVector)],
    planets: &mut [MassiveBody],
    particles: &mut [StateVector],
    active: &[bool],
    dt: f64,
) {
    if stars.is_empty() {
        return;
    }
    for b in planets.iter_mut() {
        b.state.vel += star_acceleration(stars, &b.state.pos) * dt;
    }
    for (p, _) in particles.iter_mut().zip(active).filter(|(_, a)| **a) {
        p.vel += star_acceleration(stars, &p.pos) * dt;
    }
}

/// Substeps of `dt` needed for the stars to move at most
/// [`STAR_STEP_FRACTION`] of their distance per substep (a power of two, at
/// most [`MAX_STAR_SUBSTEPS`]).
fn star_substeps(stars: &[(f64, StateVector)], dt: f64) -> usize {
    let mut n = 1;
    for (_, star) in stars {
        let h_max = STAR_STEP_FRACTION * star.pos.norm() / star.vel.norm();
        while dt / n as f64 > h_max && n < MAX_STAR_SUBSTEPS {
            n *= 2;
        }
    }
    n
}

/// The system being integrated.
struct System {
    planets: Vec<MassiveBody>,
    particles: Vec<StateVector>,
    active: Vec<bool>,
    config: SimConfig,
    /// Fate of every particle that is no longer integrated.
    removed: Vec<Option<Fate>>,
    /// Whether the planets have ever forced a shorter step.
    halved: bool,
}

impl System {
    /// Advance by `h` with `hybrid_step`, in halves (and halves of halves, up
    /// to `halvings` deep) wherever `hybrid_step` would refuse the step for
    /// the planets as they are at that moment. `false` if even that is not
    /// enough; the system has then been advanced by part of `h`.
    fn advance(&mut self, h: f64, halvings: u32) -> bool {
        if validate_timestep(&self.planets, h).is_ok() {
            let report = hybrid_step(
                &mut self.planets,
                &mut self.particles,
                &mut self.active,
                h,
                &self.config,
            );
            // The outer removal radius is infinite, so a boundary removal
            // is a particle inside `COLLISION_RADIUS_AU`.
            for removal in &report.boundary_removals {
                self.removed[removal.particle_index] = Some(Fate::Collided);
            }
            for encounter in &report.unresolved {
                self.removed[encounter.particle_index] = Some(Fate::Unresolved);
            }
            return true;
        }
        self.halved = true;
        halvings > 0 && self.advance(0.5 * h, halvings - 1) && self.advance(0.5 * h, halvings - 1)
    }
}

/// What [`evolve`] returns.
#[derive(Debug, Clone)]
pub struct Evolved {
    /// One entry per particle.
    pub fates: Vec<Fate>,
    /// The planets at the end (or at the halt).
    pub planets: Vec<MassiveBody>,
    /// First time the planets forced a shorter step [Myr].
    pub first_planet_substep_myr: Option<f64>,
    /// Time at which the run was stopped because a planet's orbit had
    /// shrunk below what [`MAX_PLANET_HALVINGS`] resolves [Myr].
    pub halted_myr: Option<f64>,
}

/// Carry `particles` (heliocentric) around `planets` through `passages`.
pub fn evolve(
    planets: &[MassiveBody],
    particles: &[StateVector],
    passages: &[Passage],
    settings: &Settings,
) -> Evolved {
    let dt = settings.dt_days;
    let config = SimConfig {
        dt,
        t_start: 0.0,
        t_end: settings.duration_myr * 1.0e6 * YEAR_DAYS,
        removal_inner_au: COLLISION_RADIUS_AU,
        removal_outer_au: f64::INFINITY,
        snapshot_interval_days: f64::INFINITY,
        hybrid_changeover_hill: 3.0,
        bs_epsilon: 1.0e-10,
    };
    let myr = 1.0e6 * YEAR_DAYS;
    let n_steps = (config.t_end / dt).round().max(1.0) as usize;
    let mut system = System {
        planets: planets.to_vec(),
        particles: particles.to_vec(),
        active: vec![true; particles.len()],
        config,
        removed: vec![None; particles.len()],
        halved: false,
    };
    let mut sky = Sky::new(passages);
    let mut first_planet_substep_myr = None;
    let mut halted_myr = None;
    // Kick–step–kick with the stars' kicks of adjacent steps merged: the
    // kick at time t carries half of the step before it and half of the
    // step after it.
    let mut h_prev = 0.0;
    let mut t = 0.0;
    'run: for step in 0..n_steps {
        let t0 = step as f64 * dt;
        t = t0;
        let mut stars = sky.stars(t0);
        let n = star_substeps(&stars, dt);
        let h = dt / n as f64;
        for sub in 0..n {
            if sub > 0 {
                t = t0 + sub as f64 * h;
                stars = sky.stars(t);
            }
            star_kick(
                &stars,
                &mut system.planets,
                &mut system.particles,
                &system.active,
                0.5 * (h_prev + h),
            );
            h_prev = h;
            let completed = system.advance(h, MAX_PLANET_HALVINGS);
            if system.halved && first_planet_substep_myr.is_none() {
                first_planet_substep_myr = Some(t / myr);
            }
            if !completed {
                halted_myr = Some(t / myr);
                break 'run;
            }
        }
        t = t0 + dt;
        for (k, p) in system.particles.iter().enumerate() {
            if !system.active[k] {
                continue;
            }
            let r = p.pos.norm();
            let energy = 0.5 * p.vel.norm_squared() - GM_SUN / r;
            if (r > ACTIVE_RADIUS_AU && energy > 0.0) || r > STRIP_RADIUS_AU || !r.is_finite() {
                system.active[k] = false;
                system.removed[k] = Some(Fate::Ejected {
                    v_inf_kms: (2.0 * energy).max(0.0).sqrt() / KMS_TO_AUDAY,
                    t_myr: t / myr,
                });
            }
        }
    }
    let stars = sky.stars(t);
    star_kick(
        &stars,
        &mut system.planets,
        &mut system.particles,
        &system.active,
        0.5 * h_prev,
    );
    let System {
        planets,
        particles: parts,
        removed,
        ..
    } = system;
    let (bary, mu) = barycentre(&planets);
    let fates = parts
        .iter()
        .zip(removed)
        .map(|(p, removed)| {
            removed.unwrap_or_else(|| {
                let rel = StateVector::new(p.pos - bary.pos, p.vel - bary.vel);
                let energy = 0.5 * rel.vel.norm_squared() - mu / rel.pos.norm();
                if energy < 0.0 {
                    Fate::Bound(cartesian_to_elements(&rel, mu))
                } else {
                    Fate::Ejected {
                        v_inf_kms: (2.0 * energy).sqrt() / KMS_TO_AUDAY,
                        t_myr: settings.duration_myr,
                    }
                }
            })
        })
        .collect();
    Evolved {
        fates,
        planets,
        first_planet_substep_myr,
        halted_myr,
    }
}

/// A cold disk: `n` particles on circular orbits in the `xy` plane, uniform
/// in semimajor axis between the edges of `model`'s disk.
fn cold_disk<R: Rng>(rng: &mut R, model: Model, n: usize) -> Vec<StateVector> {
    let (a_in, a_out) = model.disk_au();
    (0..n)
        .map(|_| {
            let a = rng.gen_range(a_in..a_out);
            let phase: f64 = rng.gen_range(0.0..std::f64::consts::TAU);
            let v = (GM_SUN / a).sqrt();
            let (s, c) = phase.sin_cos();
            StateVector::new(
                Vector3::new(a * c, a * s, 0.0),
                Vector3::new(-v * s, v * c, 0.0),
            )
        })
        .collect()
}

/// Run system number `index` of an ensemble with base `seed`: its own
/// cluster radius, encounter history, planet phases and disk.
pub fn run_system(
    model: Model,
    n_particles: usize,
    seed: u64,
    index: usize,
    settings: &Settings,
) -> SystemOutcome {
    let system_seed = seed.wrapping_mul(1_000_003).wrapping_add(index as u64);
    let mut rng = StdRng::seed_from_u64(system_seed);
    let (r_cluster_pc, passages) = sample_history(&mut rng, settings.duration_myr);
    let mut outcome = run_passages(model, n_particles, system_seed, passages, settings);
    outcome.r_cluster_pc = r_cluster_pc;
    outcome
}

/// Carry one system (planet angles and disk drawn from `seed`) through a
/// given list of passages. `r_cluster_pc` of the result is NaN.
pub fn run_passages(
    model: Model,
    n_particles: usize,
    seed: u64,
    passages: Vec<Passage>,
    settings: &Settings,
) -> SystemOutcome {
    let mut rng = StdRng::seed_from_u64(seed ^ 0x5eed_d15c);
    let planets_start = model.planets(seed);
    let particles = cold_disk(&mut rng, model, n_particles);
    let evolved = evolve(&planets_start, &particles, &passages, settings);
    SystemOutcome {
        r_cluster_pc: f64::NAN,
        passages,
        planets_start,
        evolved,
    }
}

/// Run `n_systems` systems in parallel (one system per worker).
pub fn run_ensemble(
    model: Model,
    n_systems: usize,
    n_particles: usize,
    seed: u64,
    settings: &Settings,
) -> Ensemble {
    let systems = worker_pool().install(|| {
        (0..n_systems)
            .into_par_iter()
            .map(|index| run_system(model, n_particles, seed, index, settings))
            .collect()
    });
    Ensemble { systems }
}

/// A set of systems and the population statistics the paper quotes.
#[derive(Debug, Clone)]
pub struct Ensemble {
    pub systems: Vec<SystemOutcome>,
}

impl Ensemble {
    fn fates(&self) -> impl Iterator<Item = &Fate> {
        self.systems.iter().flat_map(|s| s.evolved.fates.iter())
    }

    /// Number of particles over all systems.
    pub fn n_particles(&self) -> usize {
        self.fates().count()
    }

    fn fraction(&self, pred: impl Fn(&Fate) -> bool) -> f64 {
        self.fates().filter(|f| pred(f)).count() as f64 / self.n_particles() as f64
    }

    /// Fraction of all particles that were ejected.
    pub fn ejected_fraction(&self) -> f64 {
        self.fraction(|f| matches!(f, Fate::Ejected { .. }))
    }

    /// Fraction of all particles removed at the Sun.
    pub fn collided_fraction(&self) -> f64 {
        self.fraction(|f| matches!(f, Fate::Collided))
    }

    /// Fraction of all particles that end bound with elements satisfying
    /// `pred`.
    pub fn bound_fraction(&self, pred: impl Fn(&OrbitalElements) -> bool) -> f64 {
        self.fraction(|f| matches!(f, Fate::Bound(el) if pred(el)))
    }

    /// `v∞` of every ejected particle [km/s], sorted.
    pub fn ejection_speeds_kms(&self) -> Vec<f64> {
        let mut v: Vec<f64> = self
            .fates()
            .filter_map(|f| match f {
                Fate::Ejected { v_inf_kms, .. } => Some(*v_inf_kms),
                _ => None,
            })
            .collect();
        v.sort_by(f64::total_cmp);
        v
    }

    /// Planets lost over all systems (see [`SystemOutcome::planets_lost`]).
    pub fn planets_lost(&self) -> usize {
        self.systems.iter().map(SystemOutcome::planets_lost).sum()
    }

    /// Largest final planetary eccentricity over all systems.
    pub fn max_planet_eccentricity(&self) -> f64 {
        self.systems
            .iter()
            .map(SystemOutcome::max_planet_eccentricity)
            .fold(0.0, f64::max)
    }

    /// Particles dropped in an unresolved close encounter ([`Fate::Unresolved`]).
    pub fn unresolved(&self) -> usize {
        self.fates()
            .filter(|f| matches!(f, Fate::Unresolved))
            .count()
    }

    /// Systems halted before the end (see [`Evolved::halted_myr`]).
    pub fn halted(&self) -> usize {
        self.systems
            .iter()
            .filter(|s| s.evolved.halted_myr.is_some())
            .count()
    }

    /// Systems in which the planets forced a shorter step at some point.
    pub fn substepped(&self) -> usize {
        self.systems
            .iter()
            .filter(|s| s.evolved.first_planet_substep_myr.is_some())
            .count()
    }

    /// Standard error of the ejected fraction from the scatter between
    /// systems (the systems, not the particles, are the independent draws).
    pub fn ejected_fraction_stderr(&self) -> f64 {
        let per: Vec<f64> = self
            .systems
            .iter()
            .map(SystemOutcome::ejected_fraction)
            .collect();
        let n = per.len() as f64;
        let mean = per.iter().sum::<f64>() / n;
        let var = per.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0);
        (var / n).sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use p9_core::initial_conditions::planets::giant_planets_j2000;

    /// Jupiter alone on a circular orbit of radius `a_au`, for 2000 yr.
    fn lone_jupiter(a_au: f64) -> Evolved {
        let mut jupiter = giant_planets_j2000().swap_remove(0);
        let v = (GM_SUN / a_au).sqrt();
        jupiter.state = StateVector::new(Vector3::new(a_au, 0.0, 0.0), Vector3::new(0.0, v, 0.0));
        let settings = Settings {
            duration_myr: 2.0e-3,
            ..Settings::paper()
        };
        evolve(&[jupiter], &[], &[], &settings)
    }

    /// `hybrid_step` takes 200 d for Jupiter at 5.2 au, panics for a Jupiter
    /// at 4 au (period 2922 d, limit 146 d) and at 1 au; `evolve` halves the
    /// step for the first and halts for the second.
    #[test]
    fn step_follows_the_planets() {
        let present = lone_jupiter(5.2);
        assert!(present.first_planet_substep_myr.is_none() && present.halted_myr.is_none());
        let closer = lone_jupiter(4.0);
        assert_eq!(closer.first_planet_substep_myr, Some(0.0));
        assert!(closer.halted_myr.is_none());
        let (a, e) = planet_orbit(&closer.planets[0]);
        assert!((a - 4.0).abs() < 0.01 && e < 0.01, "a {a}, e {e}");
        let inner = lone_jupiter(1.0);
        assert_eq!(inner.halted_myr, Some(0.0));
    }
}
