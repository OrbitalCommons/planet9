//! S2: transfer of polar-corridor objects to the giant planets under Planet
//! Nine (Section 2.2).
//!
//! # What the paper did
//!
//! From the Batygin et al. (2019) simulations (1e4 particles, 4 Ga), the 119
//! trajectories that reach a < 1000 AU, q < 30.1 AU and 70 <= i <= 110 deg
//! (after 2 Ga) are taken as the source. S2 holds 2000 particles sampled from
//! those 119 (semi-major axis perturbed at the 1e-6 level, mean anomaly
//! randomised) and integrates them forward for 1 Ga with the four outer
//! planets, Planet Nine and the inner planets' J2 (solar radius 4 AU). A
//! particle removed by collision, ejection or q > 30.1 AU is replaced by a
//! fresh sample; 51135 trajectories are generated. A trajectory "approaches"
//! a planet when its semi-major axis is within three Hill radii of the
//! planet's at a 10 ka output: 432, 186, 53 and 2 trajectories approach
//! Neptune, Uranus, Saturn and Jupiter. The two that reach Jupiter have
//! i ~ 41 deg and i ~ 93 deg.
//!
//! # What blocks a like-for-like reproduction
//!
//! - **The 119 source orbits are not published.** Only the selection box is.
//!   [`draw_corridor_entrant`] is a stand-in that samples the box (see its
//!   doc for the assumed ranges), so every S2 number below is conditional on
//!   that stand-in.
//! - **Planet Nine's parameters are not stated** in this paper. They are
//!   inherited from Batygin et al. (2019). This module uses
//!   `P9Params::revised_2019` (5 M_earth, a = 500 AU, e = 0.25, i = 20 deg),
//!   which `p9_core` records as that paper's revised orbit; we have not
//!   checked which of that paper's runs the 119 trajectories came from. The
//!   planet's orbital phase is unknown and irrelevant on these timescales.
//! - **Scale.** The paper's run is 2000 particles x 1 Ga = 2e12 particle-years
//!   at a 100-day step, about 60 CPU-days with this integrator. The long run
//!   in `tests/headline.rs` is 100 slots for 80 Ma (0.4% of that), so the four
//!   counts can only be checked for consistency with the paper's
//!   per-trajectory rates, not reproduced.

use p9_core::constants::{DEG2RAD, TWO_PI};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::types::{OrbitalElements, P9Params};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use serde::{Deserialize, Serialize};

use crate::published::{
    OUTPUT_INTERVAL_YR, POLAR_CORRIDOR_DEG, S2_APPROACH_HILL_RADII, S2_MAX_A_AU, S2_MAX_Q_AU,
    S2_SUN_RADIUS_AU, TIME_STEP_DAYS,
};
use crate::sim::{inner_planet_j2_force, parallel_map, steps_per_output, System, DEFAULT_THREADS};

/// Assumed lower edge of the source semi-major axes (AU). The paper's
/// introduction places the Planet Nine-excited population at a >~ 250 AU.
pub const STANDIN_MIN_A_AU: f64 = 250.0;
/// Assumed lower edge of the source perihelia (AU): entrants have just
/// crossed q = 30.1 AU inward.
pub const STANDIN_MIN_Q_AU: f64 = 20.0;

/// Stand-in for one of the 119 unpublished polar-corridor entrants: a uniform
/// in [250, 1000) AU, q uniform in [20, 30.1) AU, i uniform in [70, 110] deg,
/// angles uniform.
pub fn draw_corridor_entrant<R: Rng>(rng: &mut R) -> OrbitalElements {
    let a = rng.gen_range(STANDIN_MIN_A_AU..S2_MAX_A_AU);
    let q = rng.gen_range(STANDIN_MIN_Q_AU..S2_MAX_Q_AU);
    OrbitalElements {
        a,
        e: 1.0 - q / a,
        i: rng.gen_range(POLAR_CORRIDOR_DEG.0..=POLAR_CORRIDOR_DEG.1) * DEG2RAD,
        omega_big: rng.gen_range(0.0..TWO_PI),
        omega: rng.gen_range(0.0..TWO_PI),
        mean_anomaly: rng.gen_range(0.0..TWO_PI),
    }
}

/// Settings of an S2 run.
#[derive(Debug, Clone)]
pub struct S2Config {
    /// Particles held at any time (the paper: 2000).
    pub slots: usize,
    /// Span (years; the paper: 1e9).
    pub span_yr: f64,
    /// Include Planet Nine (the paper's footnote 5 run omits it).
    pub planet_nine: bool,
    /// Slots per independent sub-simulation.
    pub group_size: usize,
    /// Log each sub-simulation's counts to stderr every 10 Ma.
    pub progress: bool,
    pub seed: u64,
    pub threads: usize,
}

impl S2Config {
    /// The paper's settings at a reduced scale of `slots` particles for
    /// `span_yr` years.
    pub fn reduced(slots: usize, span_yr: f64) -> Self {
        Self {
            slots,
            span_yr,
            planet_nine: true,
            group_size: 25,
            progress: false,
            seed: 200_811_242,
            threads: DEFAULT_THREADS,
        }
    }
}

/// A trajectory recorded within three Hill radii (in semi-major axis) of
/// Jupiter: the paper's S3 candidates.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct JupiterArrival {
    pub time_yr: f64,
    pub elements: OrbitalElements,
}

/// Result of an S2 run.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct S2Result {
    /// Trajectories generated (initial slots plus replacements).
    pub trajectories: usize,
    /// Trajectories that approached Neptune, Uranus, Saturn, Jupiter (the
    /// paper's order).
    pub approaches_nusj: [usize; 4],
    pub jupiter_arrivals: Vec<JupiterArrival>,
    pub ejected: usize,
    pub hit_sun: usize,
    /// Removed because the perihelion rose above 30.1 AU.
    pub perihelion_lifted: usize,
    /// Particle-years integrated.
    pub particle_years: f64,
    pub bs_failures: usize,
}

impl S2Result {
    /// Mean time a trajectory stays in the simulation (years): particle-years
    /// per trajectory. The paper's value is 2000 x 1e9 / 51135 = 39 Ma.
    pub fn mean_trajectory_time_yr(&self) -> f64 {
        self.particle_years / self.trajectories as f64
    }

    /// Approaches per trajectory, in the paper's planet order.
    pub fn approach_fractions(&self) -> [f64; 4] {
        self.approaches_nusj
            .map(|n| n as f64 / self.trajectories as f64)
    }

    fn merge(&mut self, other: S2Result) {
        self.trajectories += other.trajectories;
        for (total, part) in self.approaches_nusj.iter_mut().zip(other.approaches_nusj) {
            *total += part;
        }
        self.jupiter_arrivals.extend(other.jupiter_arrivals);
        self.ejected += other.ejected;
        self.hit_sun += other.hit_sun;
        self.perihelion_lifted += other.perihelion_lifted;
        self.particle_years += other.particle_years;
        self.bs_failures += other.bs_failures;
    }
}

/// Run S2.
pub fn run_s2(config: &S2Config) -> S2Result {
    let group_size = config.group_size.max(1);
    let n_groups = config.slots.div_ceil(group_size);
    let groups = parallel_map(n_groups, config.threads, |g| {
        let slots = group_size.min(config.slots - g * group_size);
        run_group(config, g, slots)
    });
    let mut total = S2Result {
        trajectories: 0,
        approaches_nusj: [0; 4],
        jupiter_arrivals: Vec::new(),
        ejected: 0,
        hit_sun: 0,
        perihelion_lifted: 0,
        particle_years: 0.0,
        bs_failures: 0,
    };
    for group in groups {
        total.merge(group);
    }
    total
}

fn run_group(config: &S2Config, index: usize, slots: usize) -> S2Result {
    let mut rng = StdRng::seed_from_u64(config.seed.wrapping_add(7_919 * index as u64));
    let mut bodies = giant_planets_j2000();
    if config.planet_nine {
        bodies.push(P9Params::revised_2019().to_body());
    }
    let initial: Vec<OrbitalElements> = (0..slots)
        .map(|_| draw_corridor_entrant(&mut rng))
        .collect();
    let mut system = System::new(
        bodies,
        &initial,
        false,
        TIME_STEP_DAYS,
        S2_SUN_RADIUS_AU,
        vec![inner_planet_j2_force()],
    );

    // Approach bands in semi-major axis, indexed Jupiter, Saturn, Uranus,
    // Neptune (the body order of `giant_planets_j2000`).
    let bands: Vec<(f64, f64)> = (0..4)
        .map(|j| {
            let a = system.body_elements(j).a;
            (a, S2_APPROACH_HILL_RADII * system.bodies[j].hill_radius(a))
        })
        .collect();
    // Paper order (Neptune, Uranus, Saturn, Jupiter) -> body index.
    const NUSJ: [usize; 4] = [3, 2, 1, 0];

    let mut approached = vec![[false; 4]; slots];
    let mut result = S2Result {
        trajectories: slots,
        approaches_nusj: [0; 4],
        jupiter_arrivals: Vec::new(),
        ejected: 0,
        hit_sun: 0,
        perihelion_lifted: 0,
        particle_years: 0.0,
        bs_failures: 0,
    };

    let n_outputs = (config.span_yr / OUTPUT_INTERVAL_YR).round() as usize;
    for output in 1..=n_outputs {
        system.advance(steps_per_output(TIME_STEP_DAYS));
        result.particle_years += slots as f64 * OUTPUT_INTERVAL_YR;
        let time_yr = output as f64 * OUTPUT_INTERVAL_YR;
        if config.progress && output.is_multiple_of(1000) {
            eprintln!(
                "S2 sub-simulation {index}: {time_yr:.2e} yr, {} trajectories, approaches {:?}",
                result.trajectories, result.approaches_nusj
            );
        }
        for (k, flags) in approached.iter_mut().enumerate() {
            let mut replace = false;
            if !system.active[k] {
                // Unresolved encounters are counted by the system itself.
                if !system.unresolved[k] {
                    if system.distance(k) > S2_SUN_RADIUS_AU {
                        result.ejected += 1;
                    } else {
                        result.hit_sun += 1;
                    }
                }
                replace = true;
            } else {
                let el = system.elements(k);
                if el.e < 1.0 && el.a > 0.0 {
                    if el.a * (1.0 - el.e) > S2_MAX_Q_AU {
                        result.perihelion_lifted += 1;
                        replace = true;
                    } else {
                        for (slot, &body) in NUSJ.iter().enumerate() {
                            let (a_planet, half_width) = bands[body];
                            if !flags[slot] && (el.a - a_planet).abs() < half_width {
                                flags[slot] = true;
                                result.approaches_nusj[slot] += 1;
                                if body == 0 {
                                    result.jupiter_arrivals.push(JupiterArrival {
                                        time_yr,
                                        elements: el,
                                    });
                                }
                            }
                        }
                    }
                }
            }
            if replace && output < n_outputs {
                system.set_particle(k, &draw_corridor_entrant(&mut rng));
                *flags = [false; 4];
                result.trajectories += 1;
            }
        }
    }
    result.bs_failures = system.bs_failures;
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use p9_core::constants::RAD2DEG;

    #[test]
    fn standin_entrants_satisfy_the_papers_selection() {
        let mut rng = StdRng::seed_from_u64(3);
        for _ in 0..2000 {
            let el = draw_corridor_entrant(&mut rng);
            assert!(el.a < S2_MAX_A_AU);
            assert!(el.a * (1.0 - el.e) < S2_MAX_Q_AU);
            let i = el.i * RAD2DEG;
            assert!((70.0..=110.0).contains(&i));
        }
    }

    #[test]
    fn approach_bands_are_three_hill_radii() {
        // Jupiter: r_H = 5.2 (9.55e-4 / 3)^(1/3) = 0.355 AU, band +-1.07 AU.
        let jupiter = &giant_planets_j2000()[0];
        let band = S2_APPROACH_HILL_RADII * jupiter.hill_radius(5.2026);
        assert!((band - 1.065).abs() < 0.01, "band = {band}");
    }
}
