//! The Sec. 4.2 integration: can the planet alone make comets visible?
//!
//! A 3 Jupiter-mass planet on a circular orbit at 25000 au, and 40000 massless
//! clones with its semimajor axis: eccentricities 0 to 0.99 in steps of 0.01,
//! 100 longitudes of pericentre, and inclinations 0, 90, 180 and 270 degrees
//! to the planet's orbit. The run lasts 30 Myr.
//!
//! The paper steps at 10% of the planet's period, which p9-core refuses as
//! unresolved, so the step here is shorter. It does not give the clones'
//! starting mean anomalies; [`Start`] covers two choices.

use p9_core::constants::{GM_SUN, MASS_JUPITER_SOLAR, TWO_PI, YEAR_DAYS};
use p9_core::integrator::hybrid::hybrid_step;
use p9_core::types::{cartesian_to_elements, MassiveBody, OrbitalElements, SimConfig, StateVector};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;

pub const PLANET_A_AU: f64 = 25_000.0;
pub const PLANET_MASS_JUPITER: f64 = 3.0;
pub const DURATION_YEARS: f64 = 30.0e6;
/// Perihelion below which the paper counts a clone as discoverable.
pub const VISIBLE_Q_AU: f64 = 5.0;

/// Where the clones start on their orbits.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Start {
    Perihelion,
    /// Mean anomaly uniform over the orbit, from this seed.
    Random(u64),
}

#[derive(Debug, Clone, Copy)]
pub struct Setup {
    pub steps_per_orbit: f64,
    pub start: Start,
    /// Use every `stride`-th eccentricity and longitude.
    pub stride: usize,
}

/// Smallest perihelion each clone reached.
#[derive(Debug, Clone, Copy)]
pub struct Clone {
    pub in_plane: bool,
    pub e0: f64,
    /// Smallest perihelion of any passage by the Sun, au; the starting value if
    /// it never passed.
    pub min_q: f64,
    /// Smallest osculating perihelion at any step, au. Close to the planet this
    /// dips briefly without the clone ever nearing the Sun, so it falls as the
    /// steps get shorter.
    pub min_osculating_q: f64,
    /// The integrator could not follow an encounter with the planet.
    pub unresolved: bool,
}

pub fn run(setup: Setup) -> Vec<Clone> {
    let circle = OrbitalElements {
        a: PLANET_A_AU,
        e: 0.0,
        i: 0.0,
        omega_big: 0.0,
        omega: 0.0,
        mean_anomaly: 0.0,
    };
    let mass = PLANET_MASS_JUPITER * MASS_JUPITER_SOLAR;
    let gm = mass * GM_SUN;
    let planet = MassiveBody {
        name: "Planet X".into(),
        gm,
        mass,
        state: circle.to_state_vector(GM_SUN + gm),
        radius_au: 0.0,
    };
    let dt = TWO_PI / circle.mean_motion(GM_SUN + gm) / setup.steps_per_orbit;
    let steps = (DURATION_YEARS * YEAR_DAYS / dt).round() as u64;
    let config = SimConfig {
        dt,
        t_start: 0.0,
        t_end: steps as f64 * dt,
        removal_inner_au: 0.0,
        removal_outer_au: f64::INFINITY,
        snapshot_interval_days: f64::INFINITY,
        hybrid_changeover_hill: 3.0,
        bs_epsilon: 1e-11,
    };

    let mut rng = StdRng::seed_from_u64(match setup.start {
        Start::Perihelion => 0,
        Start::Random(seed) => seed,
    });
    let mut initial = Vec::new();
    for quarter in 0..4 {
        for e in (0..100).step_by(setup.stride) {
            for w in (0..100).step_by(setup.stride) {
                initial.push((
                    quarter % 2 == 0,
                    OrbitalElements {
                        e: e as f64 / 100.0,
                        i: f64::from(quarter) * 0.25 * TWO_PI,
                        omega: w as f64 / 100.0 * TWO_PI,
                        mean_anomaly: match setup.start {
                            Start::Perihelion => 0.0,
                            Start::Random(_) => rng.gen::<f64>() * TWO_PI,
                        },
                        ..circle
                    },
                ));
            }
        }
    }

    initial
        .par_chunks(50)
        .flat_map_iter(|chunk| {
            let mut bodies = [planet.clone()];
            let mut states: Vec<StateVector> = chunk
                .iter()
                .map(|(_, el)| el.to_state_vector(GM_SUN))
                .collect();
            let mut active = vec![true; chunk.len()];
            let mut clones: Vec<Clone> = chunk
                .iter()
                .map(|(in_plane, el)| Clone {
                    in_plane: *in_plane,
                    e0: el.e,
                    min_q: el.a * (1.0 - el.e),
                    min_osculating_q: el.a * (1.0 - el.e),
                    unresolved: false,
                })
                .collect();
            let mut inward: Vec<bool> = states.iter().map(|s| s.pos.dot(&s.vel) < 0.0).collect();
            for _ in 0..steps {
                let report = hybrid_step(&mut bodies, &mut states, &mut active, dt, &config);
                for lost in &report.unresolved {
                    clones[lost.particle_index].unresolved = true;
                }
                for (k, state) in states.iter().enumerate() {
                    if !active[k] {
                        continue;
                    }
                    let el = cartesian_to_elements(state, GM_SUN);
                    let q = el.a * (1.0 - el.e);
                    let clone = &mut clones[k];
                    clone.min_osculating_q = clone.min_osculating_q.min(q);
                    let now_inward = state.pos.dot(&state.vel) < 0.0;
                    if inward[k] && !now_inward && state.pos.norm() < 0.5 * PLANET_A_AU {
                        clone.min_q = clone.min_q.min(q);
                    }
                    inward[k] = now_inward;
                }
            }
            clones
        })
        .collect()
}

/// Number of clones, in or out of the planet's plane, that became visible.
pub fn visible(clones: &[Clone], in_plane: bool) -> usize {
    clones
        .iter()
        .filter(|c| c.in_plane == in_plane && c.min_q < VISIBLE_Q_AU)
        .count()
}

/// Comets needed to supply the stream: one new member every
/// `years_per_discovery` for 30 Myr, each with chance `visible_fraction` of
/// being perturbed into view (Sec. 4.2).
pub fn parent_population(years_per_discovery: f64, visible_fraction: f64) -> f64 {
    DURATION_YEARS / years_per_discovery / visible_fraction
}
