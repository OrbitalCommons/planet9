//! The dynamical experiment of Sect. 2–3: a planetesimal disk scattered by
//! the migrating giant planets, with and without the birth cluster.
//!
//! # What is integrated
//!
//! - Sun, Jupiter, Saturn, Uranus and Neptune as an N-body system with the
//!   artificial migration forces of [`crate::migration`].
//! - Massless planetesimals, initially at 4–30 au with a flat distribution in
//!   semimajor axis (the paper's "reference surface density profile,
//!   Sigma ∝ 1/r", for which Table 1's zones hold equal numbers per au) and
//!   Rayleigh eccentricities and inclinations (`sigma_e = 0.1`,
//!   `sigma_i = 0.05`, Nesvorný et al. 2020, Sect. 2).
//! - In the cluster runs, the tide of the Plummer cluster (M = 1200 M_sun,
//!   r_P = 0.35 pc) with the Sun on a circular orbit at `sqrt(2/3) r_P`
//!   (Sect. 2), and every cluster star of the encounter history as a body on
//!   its hyperbola about the Sun while it is inside 0.1 pc.
//! - In the Galaxy run, the Galactic disk tide of `p9-core`. Field-star
//!   passages (the paper releases them at 1 pc) are left out: over the 10 Myr
//!   integrated here Fig. 3 shows none closer than 10^4 au.
//!
//! # Integrator
//!
//! The scheme of `p9_core::integrator::hybrid` (Wisdom–Holman with a
//! Bulirsch–Stoer changeover inside 3 Hill radii of a planet, the role
//! `swift_rmvs4` plays in the paper), assembled here from the core pieces
//! (`changeover_radii`, `find_close_encounters`, `kick_bodies`,
//! `kepler_drift`, `bs_step`) so that a planetesimal that hits a planet or
//! whose Bulirsch–Stoer step does not converge is removed and counted. The
//! step is 0.5 yr. The slowly varying forces (stars, cluster tide, Galactic
//! tide) are applied as symmetric kicks every `slow_every` steps, and the
//! migration force every step. Planetesimals closer than 2.5 au to the Sun
//! are removed. Planetesimals are massless, so the particle set is split into
//! chunks that each carry their own copy of the planets and run in parallel;
//! the result does not depend on the number of threads.

use nalgebra::Vector3;
use p9_core::constants::{GM_SUN, PC_AU, YEAR_DAYS};
use p9_core::forces::galactic_tide::galactic_tide_acceleration;
use p9_core::integrator::bulirsch_stoer::{bs_step, changeover_k};
use p9_core::integrator::hybrid::{changeover_radii, find_close_encounters};
use p9_core::integrator::kepler_step::kepler_drift;
use p9_core::integrator::kick::kick_bodies;
use p9_core::types::{
    cartesian_to_elements, elements_to_cartesian, MassiveBody, OrbitalElements, StateVector,
};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use rayon::ThreadPoolBuilder;
use std::f64::consts::PI;

use crate::cluster::{CLUSTER_MASS_MSUN, PLUMMER_RADIUS_PC};
use crate::migration::{initial_planets, migration_kick};
use crate::stars::{Star, RELEASE_RADIUS_PC};

/// Inner and outer edge of the planetesimal disk, au (Sect. 2, Table 1).
pub const DISK_INNER_AU: f64 = 4.0;
pub const DISK_OUTER_AU: f64 = 30.0;
/// Rayleigh scales of the initial eccentricities and inclinations (rad)
/// (Nesvorný et al. 2020, Sect. 2).
pub const DISK_SIGMA_E: f64 = 0.1;
pub const DISK_SIGMA_I: f64 = 0.05;

/// Inclination of the Sun's cluster orbit to the ecliptic, degrees. Not
/// published; the Galactic value is used as a neutral choice.
pub const CLUSTER_ORBIT_INCL_DEG: f64 = 60.0;

/// What surrounds the solar system.
#[derive(Debug, Clone)]
pub enum Environment {
    /// No cluster: Galactic tide only.
    Galaxy,
    /// Plummer cluster tide plus the listed stellar passages.
    Cluster { stars: Vec<Star> },
}

/// Numerical settings.
#[derive(Debug, Clone)]
pub struct Settings {
    /// Step, days.
    pub dt_days: f64,
    /// Slow forces are kicked every this many steps.
    pub slow_every: usize,
    /// Planetesimals closer to the Sun than this are removed, au.
    pub removal_inner_au: f64,
    /// Planetesimals farther than this are removed, au.
    pub removal_outer_au: f64,
    /// Worker threads.
    pub threads: usize,
    /// Planetesimals per parallel chunk.
    pub chunk: usize,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            dt_days: 0.5 * YEAR_DAYS,
            slow_every: 4,
            removal_inner_au: 2.5,
            removal_outer_au: 2.0e5,
            threads: 6,
            chunk: 24,
        }
    }
}

/// Planets and planetesimals at one time.
#[derive(Debug, Clone)]
pub struct System {
    pub t_days: f64,
    pub planets: Vec<MassiveBody>,
    pub particles: Vec<StateVector>,
    pub active: Vec<bool>,
    /// Initial semimajor axis of each planetesimal, au (its source zone).
    pub a0: Vec<f64>,
    /// Planetesimals removed for hitting a planet or for a Bulirsch–Stoer
    /// step that did not converge.
    pub bs_failures: usize,
}

fn rayleigh<R: Rng>(rng: &mut R, sigma: f64) -> f64 {
    let u: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
    sigma * (-2.0 * u.ln()).sqrt()
}

/// A disk of `n` planetesimals between `a_min` and `a_max` (flat in `a`),
/// with the planets at their pre-migration orbits, at t = 0.
pub fn initial_system(n: usize, a_min: f64, a_max: f64, seed: u64) -> System {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut particles = Vec::with_capacity(n);
    let mut a0 = Vec::with_capacity(n);
    for _ in 0..n {
        let a = rng.gen_range(a_min..a_max);
        let e = loop {
            let e = rayleigh(&mut rng, DISK_SIGMA_E);
            if e < 0.5 {
                break e;
            }
        };
        let el = OrbitalElements {
            a,
            e,
            i: rayleigh(&mut rng, DISK_SIGMA_I),
            omega_big: rng.gen_range(0.0..2.0 * PI),
            omega: rng.gen_range(0.0..2.0 * PI),
            mean_anomaly: rng.gen_range(0.0..2.0 * PI),
        };
        particles.push(elements_to_cartesian(&el, GM_SUN));
        a0.push(a);
    }
    System {
        t_days: 0.0,
        planets: initial_planets(),
        active: vec![true; n],
        particles,
        a0,
        bs_failures: 0,
    }
}

/// Heliocentric position of the cluster centre's mirror: the Sun's position
/// on its circular cluster orbit at `t_days`, au, in the ecliptic frame.
fn sun_in_cluster(t_days: f64) -> Vector3<f64> {
    let rp = PLUMMER_RADIUS_PC * PC_AU;
    let r = (2.0f64 / 3.0).sqrt() * rp;
    let omega = (GM_SUN * CLUSTER_MASS_MSUN / (r * r + rp * rp).powf(1.5)).sqrt();
    let (s, c) = (omega * t_days).sin_cos();
    let (si, ci) = CLUSTER_ORBIT_INCL_DEG.to_radians().sin_cos();
    Vector3::new(r * c, r * s * ci, r * s * si)
}

/// Plummer acceleration at cluster-centric position `x`, au/day^2.
fn plummer_acceleration(x: &Vector3<f64>) -> Vector3<f64> {
    let rp = PLUMMER_RADIUS_PC * PC_AU;
    -GM_SUN * CLUSTER_MASS_MSUN * x / (x.norm_squared() + rp * rp).powf(1.5)
}

/// Tidal acceleration of the Plummer cluster at heliocentric position `pos`
/// when the Sun is at cluster-centric `sun`: the cluster's pull there minus
/// its pull on the Sun.
pub fn cluster_tide(pos: &Vector3<f64>, sun: &Vector3<f64>) -> Vector3<f64> {
    plummer_acceleration(&(sun + pos)) - plummer_acceleration(sun)
}

/// The slow forces frozen at one instant.
struct SlowField {
    galaxy: bool,
    sun: Vector3<f64>,
    stars: Vec<(f64, Vector3<f64>)>,
}

impl SlowField {
    fn at(env: &Environment, t_days: f64) -> Self {
        match env {
            Environment::Galaxy => Self {
                galaxy: true,
                sun: Vector3::zeros(),
                stars: Vec::new(),
            },
            Environment::Cluster { stars } => Self {
                galaxy: false,
                sun: sun_in_cluster(t_days),
                stars: stars
                    .iter()
                    .filter(|s| s.present(t_days))
                    .map(|s| (s.gm(), s.position(t_days)))
                    .collect(),
            },
        }
    }

    fn acceleration(&self, pos: &Vector3<f64>) -> Vector3<f64> {
        if self.galaxy {
            return galactic_tide_acceleration(pos);
        }
        let mut acc = cluster_tide(pos, &self.sun);
        for (gm, star) in &self.stars {
            // Direct pull of the star plus the Sun's recoil.
            let dr = pos - star;
            acc -= *gm * (dr / dr.norm().powi(3) + star / star.norm().powi(3));
        }
        acc
    }

    fn kick(&self, planets: &mut [MassiveBody], parts: &mut [StateVector], dt: f64) {
        for p in planets.iter_mut() {
            p.state.vel += dt * self.acceleration(&p.state.pos);
        }
        for p in parts.iter_mut() {
            p.vel += dt * self.acceleration(&p.pos);
        }
    }
}

/// Changeover radius in Hill radii and Bulirsch–Stoer tolerance.
const CHANGEOVER_HILL: f64 = 3.0;
const BS_EPSILON: f64 = 1.0e-10;

/// Planet kick on the planetesimals with the Chambers force partition:
/// `K(d)` of each planet's direct pull (the rest is integrated by
/// Bulirsch–Stoer in the drift) plus the full indirect term.
fn planet_kick(
    parts: &mut [StateVector],
    alive: &[bool],
    planets: &[MassiveBody],
    r_crit: &[f64],
    dt: f64,
) {
    let indirect: Vector3<f64> = planets
        .iter()
        .map(|b| b.state.pos * (b.gm / b.state.pos.norm().powi(3)))
        .sum();
    for (p, _) in parts.iter_mut().zip(alive).filter(|(_, a)| **a) {
        let mut acc = -indirect;
        for (b, &rc) in planets.iter().zip(r_crit) {
            let dr = p.pos - b.state.pos;
            let d = dr.norm();
            acc -= dr * (changeover_k(d, rc) * b.gm / (d * d * d));
        }
        p.vel += dt * acc;
    }
}

/// One hybrid step of `dt` days: the scheme of
/// `p9_core::integrator::hybrid::hybrid_step`, assembled from the same core
/// pieces so that a planetesimal whose Bulirsch–Stoer step does not converge,
/// or that is inside a planet, is removed (and counted) instead of being
/// carried along. Returns the number removed that way.
fn hybrid_step(
    planets: &mut [MassiveBody],
    parts: &mut [StateVector],
    alive: &mut [bool],
    s: &Settings,
) -> usize {
    let dt = s.dt_days;
    let r_crit = changeover_radii(planets, CHANGEOVER_HILL);
    let needs_bs = find_close_encounters(parts, alive, planets, &r_crit, dt);
    kick_bodies(planets, 0.5 * dt);
    planet_kick(parts, alive, planets, &r_crit, 0.5 * dt);
    let at_start = planets.to_vec();
    for b in planets.iter_mut() {
        b.state = kepler_drift(&b.state, dt, GM_SUN + b.gm);
    }
    let mut lost = 0;
    for (k, p) in parts.iter_mut().enumerate() {
        if !alive[k] {
            continue;
        }
        if needs_bs[k] {
            let (new_state, converged) = bs_step(p, &at_start, &r_crit, dt, BS_EPSILON);
            let hit = planets
                .iter()
                .any(|b| (new_state.pos - b.state.pos).norm() < b.radius_au);
            if !converged || hit {
                alive[k] = false;
                lost += 1;
                continue;
            }
            *p = new_state;
        } else {
            *p = kepler_drift(p, dt, GM_SUN);
        }
    }
    kick_bodies(planets, 0.5 * dt);
    planet_kick(parts, alive, planets, &r_crit, 0.5 * dt);
    for (p, a) in parts.iter().zip(alive.iter_mut()) {
        let r = p.pos.norm();
        if r < s.removal_inner_au || r > s.removal_outer_au {
            *a = false;
        }
    }
    lost
}

/// Advance one chunk of (all active) planetesimals with its own copy of the
/// planets. Returns the planets at the end and the count of planetesimals
/// lost to planet impacts or failed Bulirsch–Stoer steps.
fn advance_chunk(
    mut planets: Vec<MassiveBody>,
    parts: &mut [StateVector],
    alive: &mut [bool],
    env: &Environment,
    t0: f64,
    n_steps: usize,
    s: &Settings,
) -> (Vec<MassiveBody>, usize) {
    let slow_dt = s.slow_every as f64 * s.dt_days;
    let release = RELEASE_RADIUS_PC * PC_AU;
    let mut failures = 0;
    let mut t = t0;
    SlowField::at(env, t).kick(&mut planets, parts, 0.5 * slow_dt);
    for step in 1..=n_steps {
        migration_kick(&mut planets, t, s.dt_days);
        failures += hybrid_step(&mut planets, parts, alive, s);
        t = t0 + step as f64 * s.dt_days;
        if step % s.slow_every == 0 {
            let w = if step == n_steps { 0.5 } else { 1.0 };
            SlowField::at(env, t).kick(&mut planets, parts, w * slow_dt);
            // Unbound bodies past the stars' release radius are gone.
            for (p, a) in parts.iter().zip(alive.iter_mut()) {
                let r = p.pos.norm();
                if *a && r > release && 0.5 * p.vel.norm_squared() > GM_SUN / r {
                    *a = false;
                }
            }
        }
    }
    (planets, failures)
}

/// Advance `system` to `t_end_days` (rounded up to a whole number of
/// slow-force intervals).
pub fn advance(system: &mut System, env: &Environment, t_end_days: f64, s: &Settings) {
    let raw = ((t_end_days - system.t_days) / s.dt_days).round().max(0.0) as usize;
    let n_steps = raw.div_ceil(s.slow_every) * s.slow_every;
    if n_steps == 0 {
        return;
    }
    let idx: Vec<usize> = (0..system.particles.len())
        .filter(|&i| system.active[i])
        .collect();
    let mut parts: Vec<StateVector> = idx.iter().map(|&i| system.particles[i]).collect();
    let mut alive = vec![true; parts.len()];
    let t0 = system.t_days;
    let planets0 = system.planets.clone();
    let pool = ThreadPoolBuilder::new()
        .num_threads(s.threads)
        .build()
        .expect("thread pool");
    let results: Vec<(Vec<MassiveBody>, usize)> = pool.install(|| {
        parts
            .par_chunks_mut(s.chunk)
            .zip(alive.par_chunks_mut(s.chunk))
            .map(|(p, a)| advance_chunk(planets0.clone(), p, a, env, t0, n_steps, s))
            .collect()
    });
    system.bs_failures += results.iter().map(|r| r.1).sum::<usize>();
    system.planets = match results.into_iter().next() {
        Some((planets, _)) => planets,
        None => advance_chunk(planets0, &mut [], &mut [], env, t0, n_steps, s).0,
    };
    for (k, &i) in idx.iter().enumerate() {
        system.particles[i] = parts[k];
        system.active[i] = alive[k];
    }
    system.t_days = t0 + n_steps as f64 * s.dt_days;
}

/// Osculating orbit of planetesimal `k` about the barycentre of the Sun and
/// planets, or `None` if it is removed or unbound. Barycentric elements are
/// used for classification because heliocentric ones wobble by about a
/// percent with Jupiter's phase at large semimajor axis.
pub fn elements_of(system: &System, k: usize) -> Option<OrbitalElements> {
    if !system.active[k] {
        return None;
    }
    let total: f64 = 1.0 + system.planets.iter().map(|b| b.mass).sum::<f64>();
    let mut bary = StateVector::zero();
    for b in &system.planets {
        bary.pos += b.state.pos * (b.mass / total);
        bary.vel += b.state.vel * (b.mass / total);
    }
    let p = &system.particles[k];
    let el = cartesian_to_elements(
        &StateVector::new(p.pos - bary.pos, p.vel - bary.vel),
        GM_SUN * total,
    );
    (el.a > 0.0 && el.e < 1.0).then_some(el)
}

/// `(a, q, i_deg)` of planetesimal `k` (see [`elements_of`]).
pub fn orbit_of(system: &System, k: usize) -> Option<(f64, f64, f64)> {
    elements_of(system, k).map(|el| (el.a, el.a * (1.0 - el.e), el.i.to_degrees()))
}

/// Semimajor axis of planet `idx`, au.
pub fn planet_a(system: &System, idx: usize) -> f64 {
    let b = &system.planets[idx];
    cartesian_to_elements(&b.state, GM_SUN + b.gm).a
}

/// Eccentricity of planet `idx`.
pub fn planet_e(system: &System, idx: usize) -> f64 {
    let b = &system.planets[idx];
    cartesian_to_elements(&b.state, GM_SUN + b.gm).e
}

fn hex(v: f64) -> String {
    format!("{:016x}", v.to_bits())
}

fn unhex(s: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(s.trim(), 16).expect("hex f64"))
}

fn state_line(tag: &str, extra: f64, s: &StateVector) -> String {
    let mut out = format!("{tag},{}", hex(extra));
    for v in s.pos.iter().chain(s.vel.iter()) {
        out.push(',');
        out.push_str(&hex(*v));
    }
    out.push('\n');
    out
}

/// Serialise the planets and the planetesimals selected by `keep`,
/// bit-exactly (hexadecimal IEEE-754), so a run can be resumed.
pub fn checkpoint_to_string(system: &System, keep: impl Fn(usize) -> bool) -> String {
    let mut out = format!("t,{}\n", hex(system.t_days));
    for p in &system.planets {
        out.push_str(&state_line("planet", p.gm, &p.state));
    }
    for k in 0..system.particles.len() {
        if !keep(k) {
            continue;
        }
        if system.active[k] {
            out.push_str(&state_line("body", system.a0[k], &system.particles[k]));
        } else {
            // A removed planetesimal: only its source zone is kept.
            out.push_str(&format!("gone,{}\n", hex(system.a0[k])));
        }
    }
    out
}

/// Inverse of [`checkpoint_to_string`]. Lines starting with `#` are comments.
pub fn checkpoint_from_str(text: &str) -> System {
    let mut system = System {
        t_days: 0.0,
        planets: initial_planets(),
        particles: Vec::new(),
        active: Vec::new(),
        a0: Vec::new(),
        bs_failures: 0,
    };
    let mut n_planet = 0;
    for line in text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
    {
        let f: Vec<&str> = line.split(',').collect();
        let state = |f: &[&str]| {
            StateVector::new(
                Vector3::new(unhex(f[2]), unhex(f[3]), unhex(f[4])),
                Vector3::new(unhex(f[5]), unhex(f[6]), unhex(f[7])),
            )
        };
        match f[0] {
            "t" => system.t_days = unhex(f[1]),
            "planet" => {
                system.planets[n_planet].state = state(&f);
                n_planet += 1;
            }
            "body" => {
                system.a0.push(unhex(f[1]));
                system.particles.push(state(&f));
                system.active.push(true);
            }
            "gone" => {
                system.a0.push(unhex(f[1]));
                system.particles.push(StateVector::zero());
                system.active.push(false);
            }
            other => panic!("unknown checkpoint record {other}"),
        }
    }
    assert_eq!(n_planet, system.planets.len(), "checkpoint planets");
    system
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::migration::{neptune_prescribed_a, NEPTUNE};

    /// The exact tide reduces to the Plummer tidal tensor close to the Sun:
    /// `-GM/(R^2+rP^2)^(3/2) [x - 3 R (R.x)/(R^2+rP^2)]`.
    #[test]
    fn tide_matches_tidal_tensor() {
        let sun = sun_in_cluster(1.0e8);
        let rp = PLUMMER_RADIUS_PC * PC_AU;
        let s2 = sun.norm_squared() + rp * rp;
        for pos in [
            Vector3::new(300.0, 0.0, 0.0),
            Vector3::new(0.0, -200.0, 150.0),
        ] {
            let tensor =
                -GM_SUN * CLUSTER_MASS_MSUN / s2.powf(1.5) * (pos - 3.0 * sun * sun.dot(&pos) / s2);
            let exact = cluster_tide(&pos, &sun);
            assert!((exact - tensor).norm() / tensor.norm() < 0.02);
        }
    }

    /// The Sun's cluster orbit has radius sqrt(2/3) r_P.
    #[test]
    fn sun_orbit_radius() {
        let r = sun_in_cluster(3.0e8).norm() / PC_AU;
        assert!((r - (2.0f64 / 3.0).sqrt() * PLUMMER_RADIUS_PC).abs() < 1.0e-9);
    }

    /// Neptune follows the prescribed Stage 1 migration, and a planetesimal
    /// far from the planets keeps its orbit, over 0.1 Myr.
    #[test]
    fn neptune_migrates_and_distant_orbit_is_kept() {
        let mut system = initial_system(1, 4.0, 30.0, 1);
        let el = OrbitalElements {
            a: 300.0,
            e: 0.5,
            i: 0.3,
            omega_big: 1.0,
            omega: 2.0,
            mean_anomaly: 3.0,
        };
        system.particles[0] = elements_to_cartesian(&el, GM_SUN);
        let settings = Settings {
            threads: 1,
            ..Settings::default()
        };
        let (a_start, q_start, _) = orbit_of(&system, 0).expect("bound");
        let mut a_sum = 0.0;
        let mut presc_sum = 0.0;
        for k in 1..=10 {
            let t = k as f64 * 1.0e4 * YEAR_DAYS;
            advance(&mut system, &Environment::Galaxy, t, &settings);
            a_sum += planet_a(&system, NEPTUNE);
            presc_sum += neptune_prescribed_a(system.t_days);
        }
        assert!(
            (a_sum - presc_sum).abs() / 10.0 < 0.1,
            "{a_sum} {presc_sum}"
        );
        let (a, q, _) = orbit_of(&system, 0).expect("bound");
        assert!(
            (a - a_start).abs() < 0.5 && (q - q_start).abs() < 0.5,
            "{a} {a_start} {q} {q_start}"
        );
    }

    #[test]
    fn checkpoint_round_trip_is_exact() {
        let mut system = initial_system(5, 4.0, 30.0, 2);
        system.active[1] = false;
        let back = checkpoint_from_str(&checkpoint_to_string(&system, |_| true));
        assert_eq!(back.active, system.active);
        assert_eq!(back.a0, system.a0);
        assert_eq!(back.particles[4].pos, system.particles[4].pos);
        assert_eq!(back.planets[3].state.vel, system.planets[3].state.vel);
    }
}
