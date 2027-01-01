//! The paper's three simulations — Galaxy, Cluster1, Cluster2 — in reduced
//! form, and the encounter-window runs that restart from a checkpoint.
//!
//! # Reduction
//!
//! The paper integrates 10^6 planetesimals for 4.6 Gyr per model (≃ 500 h on
//! 2000 cores, footnote 8). Here each model is integrated for the cluster
//! stage only, t = 0 to T = 10 Myr, with 1200 planetesimals. That is the
//! interval in which the paper's cluster acts ("the Sun leaves the cluster at
//! t = 10 Myr in our simulations", Sect. 5), and the Fernández cloud "forms
//! during close encounters of the cluster stars" (Sect. 3), the closest at
//! t ≃ 5.17 Myr. What the reduction cannot give is the 4.6 Gyr erosion of the
//! scattering disk, the slow (tau_2 = 30 Myr) Stage 2 migration that makes
//! the resonant dropouts at a ≲ 100 au, and Oort cloud formation by the
//! Galactic tide.
//!
//! # The three models
//!
//! - **Galaxy**: no cluster.
//! - **Cluster1**: Plummer tide plus an encounter history drawn from the
//!   Sect. 2 recipe at `eta = 10^3 pc^-3` (`chi = 10^4 Myr pc^-3`), keeping
//!   the "relatively distant (r ≳ 1000 au)", "typical" passages. A plain
//!   distance cut is not enough with masses drawn up to 50 M_sun: the first
//!   full run of this crate kept a 27 M_sun star passing at 1210 au at
//!   t = 6.5 Myr, a stronger perturbation than the Cluster2 star, which cut
//!   the Fernández cloud from 6.0% of the disk at 5.15 Myr to 1.7% at 10 Myr.
//!   The cut is therefore on mass-scaled distance,
//!   `d sqrt(<M*> / M*) ≥ 1000 au` for stars above the mean mass. In Fig. 3
//!   the large symbols of Cluster1 all stay beyond ≃ 5000 au.
//! - **Cluster2**: Cluster1's history plus the published closest encounter
//!   (0.17 M_sun, d ≃ 175 au, t ≃ 5.17 Myr). Its speed and orientation are
//!   not published; see [`NOMINAL_GEOMETRY`] and [`geometry_ensemble`].

use p9_core::constants::{GM_SUN, YEAR_DAYS};
use p9_core::types::{elements_to_cartesian, OrbitalElements};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use std::f64::consts::PI;
use std::time::Instant;

use crate::cluster::RESIDENCE_TIME_MYR;
use crate::encounter::{
    CLUSTER2_STAR_D_AU, CLUSTER2_STAR_T_MYR, MEAN_STELLAR_MASS_MSUN, NOMINAL_CHI_MYR_PC3,
};
use crate::migration::NEPTUNE;
use crate::nbody::{
    advance, checkpoint_from_str, checkpoint_to_string, elements_of, initial_system, orbit_of,
    planet_a, Environment, Settings, System, DISK_INNER_AU, DISK_OUTER_AU,
};
use crate::stars::{cluster2_star, sample_history, Star};

/// Local stellar density used to generate encounters, pc^-3: the paper's
/// nominal `chi = 10^4 Myr pc^-3` over `T = 10 Myr`.
pub const ENCOUNTER_DENSITY_PC3: f64 = NOMINAL_CHI_MYR_PC3 / RESIDENCE_TIME_MYR;

/// Cluster1 keeps only passages outside this (mass-scaled) distance, au
/// (Sect. 2).
pub const CLUSTER1_MIN_DISTANCE_AU: f64 = 1000.0;

/// Time of the restart checkpoint, Myr: 20 kyr before the closest encounter,
/// when the Cluster2 star is still ≃ 10^4 au away.
pub const CHECKPOINT_T_MYR: f64 = 5.15;

/// End of the encounter window, Myr: 10 kyr after the closest encounter,
/// when the star has receded to ≃ 5000 au.
pub const WINDOW_END_MYR: f64 = 5.18;

/// Speed at infinity (km/s) and orientation (inclination, node, argument of
/// periapsis; degrees, ecliptic) of the Cluster2 star.
#[derive(Debug, Clone, Copy)]
pub struct Geometry {
    pub v_inf_kms: f64,
    pub incl_deg: f64,
    pub node_deg: f64,
    pub argp_deg: f64,
}

/// Geometry used for the full Cluster2 run. None of it is published. The
/// speed is the mean of the gravitationally focused encounters of the Sect. 2
/// recipe (`sqrt(pi) <v>`); the 40° inclination follows the paper's remark
/// that the "slight enhancement of FCO inclinations near 40° ... is probably
/// related to the geometry of the closest encounter" (Sect. 3).
pub const NOMINAL_GEOMETRY: Geometry = Geometry {
    v_inf_kms: 1.77,
    incl_deg: 40.0,
    node_deg: 0.0,
    argp_deg: 90.0,
};

/// `n` encounter geometries drawn from the recipe: isotropic orientation and
/// a speed from the focused-encounter distribution (`v exp(-v^2 / 4<v>^2)`).
pub fn geometry_ensemble(n: usize, seed: u64) -> Vec<Geometry> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..n)
        .map(|_| {
            let u: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
            Geometry {
                v_inf_kms: (-4.0 * u.ln()).sqrt(),
                incl_deg: rng.gen_range(-1.0f64..1.0).acos().to_degrees(),
                node_deg: rng.gen_range(0.0..360.0),
                argp_deg: rng.gen_range(0.0..360.0),
            }
        })
        .collect()
}

/// The Cluster2 star at periapsis distance `d_au` with geometry `g`.
pub fn close_star(d_au: f64, g: &Geometry) -> Star {
    cluster2_star(d_au, g.v_inf_kms, g.incl_deg, g.node_deg, g.argp_deg)
}

/// Distance at which a mean-mass star would raise the same tide-impulse
/// (`∝ M* / d^2`) as `star`, au; the star's own distance if it is lighter
/// than the mean.
pub fn mass_scaled_distance_au(star: &Star) -> f64 {
    star.d_au * (MEAN_STELLAR_MASS_MSUN / star.mass_msun).sqrt().min(1.0)
}

/// Cluster1's encounter history for a seed: the recipe's passages whose
/// mass-scaled distance is at least [`CLUSTER1_MIN_DISTANCE_AU`].
pub fn cluster1_history(seed: u64) -> Vec<Star> {
    let mut rng = StdRng::seed_from_u64(seed);
    sample_history(&mut rng, ENCOUNTER_DENSITY_PC3, RESIDENCE_TIME_MYR)
        .into_iter()
        .filter(|s| mass_scaled_distance_au(s) >= CLUSTER1_MIN_DISTANCE_AU)
        .collect()
}

/// A cluster environment: `history` plus, optionally, the close star.
pub fn cluster_environment(history: &[Star], close: Option<Star>) -> Environment {
    let mut stars = history.to_vec();
    stars.extend(close);
    Environment::Cluster { stars }
}

fn myr(t: f64) -> f64 {
    t * 1.0e6 * YEAR_DAYS
}

/// Advance to `t_end_myr` in 0.25 Myr segments, logging if `verbose`.
pub fn advance_to(
    system: &mut System,
    env: &Environment,
    t_end_myr: f64,
    settings: &Settings,
    label: &str,
    verbose: bool,
) {
    let started = Instant::now();
    loop {
        let now = system.t_days / myr(1.0);
        if now >= t_end_myr - 1.0e-9 {
            break;
        }
        advance(system, env, myr((now + 0.25).min(t_end_myr)), settings);
        if verbose {
            eprintln!(
                "[{label}] t = {:.2} Myr, active {}, a_N = {:.2} au, lost {}, {:.0} s",
                system.t_days / myr(1.0),
                system.active.iter().filter(|&&a| a).count(),
                planet_a(system, NEPTUNE),
                system.bs_failures,
                started.elapsed().as_secs_f64()
            );
        }
    }
}

/// End states of the three models and the Cluster1 state at the checkpoint.
pub struct Outcome {
    pub galaxy: System,
    pub cluster1: System,
    pub cluster2: System,
    pub checkpoint: System,
    pub history: Vec<Star>,
}

/// Run Cluster1, Cluster2 and Galaxy from t = 0 to the end of the cluster
/// stage with `n_disk` planetesimals at 4–30 au. Cluster2 branches from
/// Cluster1 before its star is released at 0.1 pc. `on_checkpoint` is called
/// with Cluster1's state at [`CHECKPOINT_T_MYR`].
pub fn run_models(
    n_disk: usize,
    disk_seed: u64,
    star_seed: u64,
    settings: &Settings,
    verbose: bool,
    on_checkpoint: &mut dyn FnMut(&System),
) -> Outcome {
    let start = initial_system(n_disk, DISK_INNER_AU, DISK_OUTER_AU, disk_seed);
    let history = cluster1_history(star_seed);
    let close = close_star(CLUSTER2_STAR_D_AU, &NOMINAL_GEOMETRY);
    let branch_myr =
        ((CLUSTER2_STAR_T_MYR - close.half_window_days / myr(1.0)) / 0.25).floor() * 0.25;
    let end = RESIDENCE_TIME_MYR;

    let env1 = cluster_environment(&history, None);
    let mut cluster1 = start.clone();
    advance_to(
        &mut cluster1,
        &env1,
        branch_myr,
        settings,
        "Cluster1",
        verbose,
    );
    let mut cluster2 = cluster1.clone();
    advance_to(
        &mut cluster1,
        &env1,
        CHECKPOINT_T_MYR,
        settings,
        "Cluster1",
        verbose,
    );
    let checkpoint = cluster1.clone();
    on_checkpoint(&checkpoint);

    let env2 = cluster_environment(&history, Some(close));
    advance_to(&mut cluster2, &env2, end, settings, "Cluster2", verbose);
    advance_to(&mut cluster1, &env1, end, settings, "Cluster1", verbose);

    let mut galaxy = start;
    advance_to(
        &mut galaxy,
        &Environment::Galaxy,
        end,
        settings,
        "Galaxy",
        verbose,
    );

    Outcome {
        galaxy,
        cluster1,
        cluster2,
        checkpoint,
        history,
    }
}

/// Integrate a checkpoint through the encounter window (to
/// [`WINDOW_END_MYR`]) in the Cluster1 environment plus, optionally, a close
/// star.
pub fn encounter_window(
    checkpoint: &System,
    history: &[Star],
    close: Option<Star>,
    settings: &Settings,
) -> System {
    let mut system = checkpoint.clone();
    let env = cluster_environment(history, close);
    advance(&mut system, &env, myr(WINDOW_END_MYR), settings);
    system
}

/// The checkpoint integrated through the encounter window once per
/// `(distance, geometry)`: for each periapsis distance in `d_values_au`, one
/// end state per geometry.
pub fn window_ensemble(
    checkpoint: &System,
    history: &[Star],
    d_values_au: &[f64],
    geometries: &[Geometry],
    settings: &Settings,
) -> Vec<(f64, Vec<System>)> {
    d_values_au
        .iter()
        .map(|&d| {
            let runs = geometries
                .iter()
                .map(|g| encounter_window(checkpoint, history, Some(close_star(d, g)), settings))
                .collect();
            (d, runs)
        })
        .collect()
}

/// Cold Classical test of Sect. 4 / Fig. 11: range of initial semimajor axes
/// and minimum perihelion distance (au), Rayleigh scale of the initial
/// inclinations (degrees).
pub const CC_A_RANGE_AU: (f64, f64) = (42.0, 47.0);
pub const CC_Q_MIN_AU: f64 = 36.0;
pub const CC_SIGMA_I0_DEG: f64 = 1.5;

/// Inclination excitation of test Cold Classicals by the close star.
#[derive(Debug, Clone, Copy)]
pub struct ColdClassicalExcitation {
    /// Mean size of the change of the inclination vector `(i cos Omega,
    /// i sin Omega)` caused by the star, degrees: with-star minus no-star
    /// end states of the same bodies.
    pub delta_i_deg: f64,
    /// Mean inclination at the end without and with the star, degrees.
    pub mean_i_without_deg: f64,
    pub mean_i_with_deg: f64,
}

/// Put `n` test Cold Classicals (42 < a < 47 au, q > 36 au, Rayleigh
/// inclinations with `sigma_i = 1.5°`) around the checkpoint's planets and
/// integrate them through the encounter window with and without `star`.
pub fn cold_classical_excitation(
    checkpoint: &System,
    history: &[Star],
    star: Star,
    n: usize,
    seed: u64,
    settings: &Settings,
) -> ColdClassicalExcitation {
    let mut rng = StdRng::seed_from_u64(seed);
    let mut belt = System {
        t_days: checkpoint.t_days,
        planets: checkpoint.planets.clone(),
        particles: Vec::with_capacity(n),
        active: vec![true; n],
        a0: Vec::with_capacity(n),
        bs_failures: 0,
    };
    while belt.particles.len() < n {
        let a = rng.gen_range(CC_A_RANGE_AU.0..CC_A_RANGE_AU.1);
        let e: f64 = rng.gen_range(0.0..0.1);
        if a * (1.0 - e) < CC_Q_MIN_AU {
            continue;
        }
        let u: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
        let el = OrbitalElements {
            a,
            e,
            i: CC_SIGMA_I0_DEG.to_radians() * (-2.0 * u.ln()).sqrt(),
            omega_big: rng.gen_range(0.0..2.0 * PI),
            omega: rng.gen_range(0.0..2.0 * PI),
            mean_anomaly: rng.gen_range(0.0..2.0 * PI),
        };
        belt.particles.push(elements_to_cartesian(&el, GM_SUN));
        belt.a0.push(a);
    }
    let without = encounter_window(&belt, history, None, settings);
    let with = encounter_window(&belt, history, Some(star), settings);
    let (mut delta, mut i0, mut i1, mut count) = (0.0, 0.0, 0.0, 0usize);
    for k in 0..n {
        let (Some(a), Some(b)) = (elements_of(&without, k), elements_of(&with, k)) else {
            continue;
        };
        let (ax, ay) = (a.i * a.omega_big.cos(), a.i * a.omega_big.sin());
        let (bx, by) = (b.i * b.omega_big.cos(), b.i * b.omega_big.sin());
        delta += (bx - ax).hypot(by - ay);
        i0 += a.i;
        i1 += b.i;
        count += 1;
    }
    let scale = (count.max(1) as f64).recip();
    ColdClassicalExcitation {
        delta_i_deg: (delta * scale).to_degrees(),
        mean_i_without_deg: (i0 * scale).to_degrees(),
        mean_i_with_deg: (i1 * scale).to_degrees(),
    }
}

/// Planetesimals, disk seed and encounter-history seed of the full run that
/// produced the stored checkpoint (`tests/paper_scale.rs`).
pub const FULL_RUN_N_DISK: usize = 1200;
pub const FULL_RUN_DISK_SEED: u64 = 20230821;
pub const FULL_RUN_STAR_SEED: u64 = 1;

/// The stored checkpoint keeps the bodies with semimajor axis above this, au:
/// the ones a stellar passage can turn into SDOs or Fernández cloud objects.
pub const CHECKPOINT_A_MIN_AU: f64 = 45.0;

const CHECKPOINT_CSV: &str = include_str!("../data/cluster1_checkpoint_5p15myr.csv");

/// Text of the stored checkpoint file for a Cluster1 state at
/// [`CHECKPOINT_T_MYR`].
pub fn checkpoint_file_text(system: &System) -> String {
    let body = checkpoint_to_string(system, |k| {
        orbit_of(system, k).is_some_and(|(a, _, _)| a > CHECKPOINT_A_MIN_AU)
    });
    format!(
        "# Cluster1 at t = {CHECKPOINT_T_MYR} Myr: planets and the planetesimals with a > {CHECKPOINT_A_MIN_AU} au.\n\
         # Written by tests/paper_scale.rs (P9_NESVORNY_DUMP_DIR) from {FULL_RUN_N_DISK} planetesimals at 4-30 au,\n\
         # disk seed {FULL_RUN_DISK_SEED}, encounter-history seed {FULL_RUN_STAR_SEED}.\n\
         # Records: t,<days> | planet,<GM>,<x y z vx vy vz> | body,<initial a>,<x y z vx vy vz>;\n\
         # numbers are IEEE-754 doubles in hexadecimal, au and au/day, heliocentric ecliptic.\n{body}"
    )
}

/// Cluster1 at [`CHECKPOINT_T_MYR`] from the full run: the planets and the
/// planetesimals with a > 45 au.
pub fn stored_checkpoint() -> System {
    checkpoint_from_str(CHECKPOINT_CSV)
}

/// Audited unresolved retirements in the archived Galaxy/Cluster1/Cluster2 run.
/// The checkpoint format omits removal reasons; these counts come from the
/// core report log, not `System::bs_failures` reconstructed by the loader.
pub const ARCHIVED_STAGE_UNRESOLVED: [usize; 3] = [1, 0, 0];

/// Fresh depth-20, 10 Myr end states recorded on 2026-12-31 (d978b8b).
/// Supersedes the old three-model readout; the older checkpoint remains an
/// explicitly historical input to the separate encounter-window experiment.
pub fn archived_cluster_stage_models() -> [System; 3] {
    [
        include_str!("../data/depth20_galaxy_10myr.csv"),
        include_str!("../data/depth20_cluster1_10myr.csv"),
        include_str!("../data/depth20_cluster2_10myr.csv"),
    ]
    .map(checkpoint_from_str)
}
