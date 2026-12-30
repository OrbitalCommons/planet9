//! Reduced-scale version of the N-body experiment of Section 6: a cold test
//! belt at 42-47 AU stirred by one additional planet.
//!
//! Differences from the paper's REBOUND/MERCURIUS setup (Sec. 6.1):
//!
//! - Jupiter and Saturn are orbit-averaged into a J2/J4 ring plus monopole
//!   (p9-core `effective_j2` / `secular_j2_acceleration`); Uranus, Neptune
//!   and the extra planet are integrated directly, the giants on circular
//!   coplanar orbits as in the paper. Uranus has to be direct: averaging it
//!   too (the p9-core `J2Jsu` field) puts Neptune's nodal frequency at
//!   ≈ −0.44″/yr instead of −0.68″/yr, which moves the ν18 resonance into
//!   the inner belt and over-excites its inclinations.
//! - Wisdom-Holman mapping (p9-core [`WhmIntegrator`]) with a fixed step
//!   instead of a hybrid integrator. A particle entering the Hill sphere of
//!   the planet or of Neptune is removed rather than followed through the
//!   encounter. Encounters between the planet and the outer belt are slow
//!   (≈ 55 m/s at 47 AU for the best-fit planet, Eq. 26), so encounters
//!   outside the Hill sphere are resolved by a step of a few years.
//! - Test-particle semimajor axes are uniform in 42-47 AU but stratified
//!   (one random draw per equal slot) rather than independent draws, so the
//!   small default belt fills every bin evenly.
//! - Elements are heliocentric osculating, about GM☉ plus the averaged
//!   monopole. With circular coplanar giants there is no forced component
//!   to remove (Sec. 6.1), as in the paper.
//!
//! Particles are independent, so each seed's planets are integrated once
//! per particle chunk (identically, the mapping is deterministic) and the
//! chunks run in parallel.

use nalgebra::Vector3;
use std::sync::Arc;

use p9_core::constants::{
    A_NEPTUNE_AU, DEG2RAD, EARTH_MASS_SOLAR, GM_JUPITER, GM_NEPTUNE, GM_SATURN, GM_SUN, GM_URANUS,
    MASS_JUPITER_SOLAR, MASS_NEPTUNE_SOLAR, MASS_SATURN_SOLAR, MASS_URANUS_SOLAR, TWO_PI,
    YEAR_DAYS,
};
use p9_core::forces::j2_secular::{effective_j2, secular_j2_acceleration};
use p9_core::forces::ExtraForce;
use p9_core::integrator::whm::WhmIntegrator;
use p9_core::types::{
    cartesian_to_elements, elements_to_cartesian, MassiveBody, OrbitalElements, SimConfig,
    StateVector,
};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;

use crate::observed::{Profile, BELT_INNER_AU, BELT_OUTER_AU};

/// The additional planet: (m_p, a_p, q_p, i_p) of Sec. 6.2.
#[derive(Debug, Clone, Copy)]
pub struct Planet {
    /// Mass (Earth masses).
    pub mass_earth: f64,
    /// Semimajor axis (AU).
    pub a_au: f64,
    /// Perihelion distance (AU).
    pub q_au: f64,
    /// Inclination (degrees).
    pub i_deg: f64,
}

impl Planet {
    /// Rank-1 planet of Table 2: (3 M⊕, 55 AU, 50 AU, 2°).
    pub fn best_fit() -> Self {
        Self {
            mass_earth: 3.0,
            a_au: 55.0,
            q_au: 50.0,
            i_deg: 2.0,
        }
    }

    /// Orbital eccentricity e_p = 1 − q_p/a_p.
    pub fn eccentricity(&self) -> f64 {
        1.0 - self.q_au / self.a_au
    }
}

/// Run configuration.
#[derive(Debug, Clone)]
pub struct BeltConfig {
    pub planet: Planet,
    /// Test particles per seed (the paper uses 800).
    pub particles_per_seed: usize,
    /// Seeds pooled into one profile (the paper pools 2).
    pub seeds: Vec<u64>,
    /// Integration length (Myr).
    pub t_end_myr: f64,
    /// Snapshot cadence (Myr); the paper uses 1 Myr.
    pub snapshot_myr: f64,
    /// Fixed WHM step (days).
    pub dt_days: f64,
    /// Particles per parallel chunk.
    pub chunk: usize,
}

impl BeltConfig {
    /// The paper's scale for one planet: 2 × 800 particles, 100 Myr.
    pub fn paper_scale(planet: Planet) -> Self {
        Self {
            planet,
            particles_per_seed: 800,
            seeds: vec![1, 2],
            t_end_myr: 100.0,
            snapshot_myr: 1.0,
            dt_days: 1500.0,
            chunk: 40,
        }
    }

    /// Default-suite scale: 2 × 30 particles to 60 Myr, 2 Myr snapshots.
    pub fn reduced(planet: Planet) -> Self {
        Self {
            planet,
            particles_per_seed: 30,
            seeds: vec![1, 2],
            t_end_myr: 60.0,
            snapshot_myr: 2.0,
            dt_days: 1500.0,
            chunk: 3,
        }
    }
}

/// One snapshot of the pooled belt.
#[derive(Debug, Clone)]
pub struct Snapshot {
    pub t_myr: f64,
    /// (a, e, i [rad]) of every surviving bound particle.
    pub elements: Vec<(f64, f64, f64)>,
}

impl Snapshot {
    pub fn profile(&self) -> Profile {
        Profile::from_elements(&self.elements)
    }
}

/// Result of a pooled run.
#[derive(Debug, Clone)]
pub struct BeltRun {
    pub n_initial: usize,
    pub snapshots: Vec<Snapshot>,
}

/// A snapshot that passed the quality cuts of Sec. 6.4, with its score.
#[derive(Debug, Clone, Copy)]
pub struct Scored {
    pub t_myr: f64,
    pub profile: Profile,
    pub chi2_nu: f64,
    /// Fraction of the initial belt still bound.
    pub bound_fraction: f64,
}

impl BeltRun {
    /// Every snapshot passing the Sec. 6.4 cuts, scored by Eq. (24). The
    /// per-bin minimum is scaled from the paper's 20 of ≈ 320 to the
    /// particle count used here.
    pub fn scored(&self) -> Vec<Scored> {
        let min_per_bin = ((20.0 * self.n_initial as f64 / 1600.0).round() as usize).max(3);
        self.snapshots
            .iter()
            .filter_map(|s| {
                let profile = s.profile();
                let bound_fraction = s.elements.len() as f64 / self.n_initial as f64;
                let ok = profile.counts.iter().all(|&c| c >= min_per_bin) && bound_fraction >= 0.2;
                ok.then(|| Scored {
                    t_myr: s.t_myr,
                    profile,
                    chi2_nu: profile.chi2_nu(),
                    bound_fraction,
                })
            })
            .collect()
    }

    /// Best (lowest χ²ν) qualifying snapshot.
    pub fn best(&self) -> Option<Scored> {
        self.scored()
            .into_iter()
            .min_by(|a, b| a.chi2_nu.total_cmp(&b.chi2_nu))
    }
}

/// Semimajor axes (AU) of the averaged Jupiter and Saturn and of Uranus.
const A_JUPITER_AU: f64 = 5.2026;
const A_SATURN_AU: f64 = 9.5549;
const A_URANUS_AU: f64 = 19.2184;

/// (J2, J4, GM boost) of the orbit-averaged Jupiter + Saturn ring, about a
/// 1 AU reference radius.
pub fn js_ring() -> (f64, f64, f64) {
    let j2 = effective_j2(MASS_JUPITER_SOLAR, A_JUPITER_AU, 1.0)
        + effective_j2(MASS_SATURN_SOLAR, A_SATURN_AU, 1.0);
    let j4 = -0.375
        * (MASS_JUPITER_SOLAR * A_JUPITER_AU.powi(4) + MASS_SATURN_SOLAR * A_SATURN_AU.powi(4));
    (j2, j4, GM_JUPITER + GM_SATURN)
}

/// Central GM for elements: the Sun plus the averaged Jupiter + Saturn.
pub fn gm_central() -> f64 {
    GM_SUN + js_ring().2
}

fn body(name: &str, mass_solar: f64, gm: f64, state: StateVector) -> MassiveBody {
    MassiveBody {
        name: name.to_string(),
        gm,
        mass: mass_solar,
        state,
        radius_au: 0.0,
    }
}

/// Initial bodies and particles for one seed.
fn initial_conditions(cfg: &BeltConfig, seed: u64) -> (Vec<MassiveBody>, Vec<StateVector>) {
    let mut rng = StdRng::seed_from_u64(seed);
    let gm = gm_central();
    let p = cfg.planet;
    let uranus = elements_to_cartesian(
        &OrbitalElements {
            a: A_URANUS_AU,
            e: 0.0,
            i: 0.0,
            omega_big: 0.0,
            omega: 0.0,
            mean_anomaly: rng.gen_range(0.0..TWO_PI),
        },
        gm,
    );
    let neptune = elements_to_cartesian(
        &OrbitalElements {
            a: A_NEPTUNE_AU,
            e: 0.0,
            i: 0.0,
            omega_big: 0.0,
            omega: 0.0,
            mean_anomaly: rng.gen_range(0.0..TWO_PI),
        },
        gm,
    );
    let planet = elements_to_cartesian(
        &OrbitalElements {
            a: p.a_au,
            e: p.eccentricity(),
            i: p.i_deg * DEG2RAD,
            omega_big: rng.gen_range(0.0..TWO_PI),
            omega: rng.gen_range(0.0..TWO_PI),
            mean_anomaly: rng.gen_range(0.0..TWO_PI),
        },
        gm,
    );
    let m_p = p.mass_earth * EARTH_MASS_SOLAR;
    let bodies = vec![
        body("Uranus", MASS_URANUS_SOLAR, GM_URANUS, uranus),
        body("Neptune", MASS_NEPTUNE_SOLAR, GM_NEPTUNE, neptune),
        body("planet", m_p, m_p * GM_SUN, planet),
    ];
    // Uniform in a, stratified (one draw per equal-width slot) so that a
    // small belt still populates every bin evenly.
    let n = cfg.particles_per_seed;
    let width = BELT_OUTER_AU - BELT_INNER_AU;
    let particles = (0..n)
        .map(|k| {
            let a = BELT_INNER_AU + width * (k as f64 + rng.gen::<f64>()) / n as f64;
            elements_to_cartesian(
                &OrbitalElements {
                    a,
                    e: 0.0,
                    i: 0.0,
                    omega_big: 0.0,
                    omega: 0.0,
                    mean_anomaly: rng.gen_range(0.0..TWO_PI),
                },
                gm,
            )
        })
        .collect();
    (bodies, particles)
}

/// Integrate one chunk; returns per-snapshot element lists.
fn run_chunk(
    cfg: &BeltConfig,
    mut bodies: Vec<MassiveBody>,
    mut particles: Vec<StateVector>,
) -> Vec<Vec<(f64, f64, f64)>> {
    let (j2, j4, boost) = js_ring();
    let ring = ExtraForce::Custom(Arc::new(move |pos: &Vector3<f64>| {
        secular_j2_acceleration(pos, GM_SUN, j2, j4, boost, 1.0)
    }));
    let mut whm = WhmIntegrator::with_extra_forces(vec![ring]);
    whm.parallel = false;
    let mut sim = SimConfig::standard_4gyr();
    sim.dt = cfg.dt_days;
    sim.removal_inner_au = 0.5;
    sim.removal_outer_au = 500.0;
    let gm = gm_central();
    let mut active = vec![true; particles.len()];

    let steps_per_snap = (cfg.snapshot_myr * 1e6 * YEAR_DAYS / cfg.dt_days).round() as usize;
    let n_snaps = (cfg.t_end_myr / cfg.snapshot_myr).round() as usize;

    let record = |particles: &[StateVector], active: &mut [bool]| {
        let mut out = Vec::new();
        for (p, act) in particles.iter().zip(active.iter_mut()) {
            if !*act {
                continue;
            }
            let el = cartesian_to_elements(p, gm);
            if el.a <= 0.0 || el.e >= 1.0 {
                *act = false;
                continue;
            }
            out.push((el.a, el.e, el.i));
        }
        out
    };

    let mut snaps = Vec::with_capacity(n_snaps + 1);
    snaps.push(record(&particles, &mut active));
    for _ in 0..n_snaps {
        for _ in 0..steps_per_snap {
            whm.step(&mut bodies, &mut particles, &mut active, cfg.dt_days, &sim);
            // Hill-sphere removal (stand-in for resolving the encounter).
            for b in &bodies {
                let r_hill = b.hill_radius(b.state.pos.norm());
                let bp: Vector3<f64> = b.state.pos;
                for (p, act) in particles.iter().zip(active.iter_mut()) {
                    if *act && (p.pos - bp).norm() < r_hill {
                        *act = false;
                    }
                }
            }
        }
        snaps.push(record(&particles, &mut active));
    }
    snaps
}

/// Run the pooled belt experiment.
pub fn run_belt(cfg: &BeltConfig) -> BeltRun {
    let mut jobs = Vec::new();
    for &seed in &cfg.seeds {
        let (bodies, particles) = initial_conditions(cfg, seed);
        for chunk in particles.chunks(cfg.chunk.max(1)) {
            jobs.push((bodies.clone(), chunk.to_vec()));
        }
    }
    let results: Vec<Vec<Vec<(f64, f64, f64)>>> = jobs
        .into_par_iter()
        .map(|(b, p)| run_chunk(cfg, b, p))
        .collect();
    let n_snaps = results.first().map_or(0, |r| r.len());
    let snapshots = (0..n_snaps)
        .map(|k| Snapshot {
            t_myr: k as f64 * cfg.snapshot_myr,
            elements: results.iter().flat_map(|r| r[k].iter().copied()).collect(),
        })
        .collect();
    BeltRun {
        n_initial: cfg.particles_per_seed * cfg.seeds.len(),
        snapshots,
    }
}
