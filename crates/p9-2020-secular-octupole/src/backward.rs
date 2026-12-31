//! S1: back-propagation of clones of Ka'epaoka'awela (Section 2.1).
//!
//! # What the paper did
//!
//! 6200 clones of the Table 1 orbit are integrated 100 Ma backward with the
//! four outer planets only (no Planet Nine, no solar J2), as 62 sub-processes
//! of 100 particles. Whenever a sub-process holds fewer than a quarter of its
//! 100 particles, the survivors with a >= 100 AU are replicated (parents
//! chosen at random, semi-major axis changed by a fraction
//! eps ~ U(-1, 1) * 1e-6) until it holds 100 again. Orbits are recorded every
//! 10 ka.
//!
//! # What the paper states about the outcome
//!
//! Section 2.1 gives no table; its statements are
//!
//! - after 10 ka the elements "have changed drastically" (Lyapunov time
//!   ~7 ka, see [`crate::lyapunov`]);
//! - at 1 Ma "most clones follow the q ~ 5-10 AU profile as they move
//!   outwards", most of the retrograde-plane particles eject, the long-lived
//!   ones reach inclinations between 90 and 135 deg and some flip prograde;
//! - at 100 Ma the outward path along q ~ 5-20 AU "is even more prominent",
//!   and (abstract) the inclination "concentrates between 90 and 135 deg"
//!   with many clones "firmly in the trans-Neptunian domain";
//! - the final state overlaps the two regions of the Batygin & Brown (2016)
//!   synthetic high-inclination population: 30 <= a <= 100 AU with either
//!   6 <= q <= 40 AU and i <= 120 deg, or 6 <= q <= 12 AU and
//!   130 <= i <= 170 deg;
//! - polar, moderate-to-low-eccentricity orbits between Uranus and Neptune
//!   have longer average lifetimes than retrograde near-ecliptic ones (Fig. 3);
//! - "the final number of particles at the last time step exceeds 50000".
//!
//! [`SnapshotStats`] turns each of these into a number.

use p9_core::constants::{A_NEPTUNE_AU, RAD2DEG, RADIUS_SUN_AU};
use p9_core::types::{MassiveBody, OrbitalElements};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use serde::{Deserialize, Serialize};

use crate::clones::{draw_clones, perturbed_replica};
use crate::published::{
    OUTPUT_INTERVAL_YR, POLAR_CORRIDOR_DEG, S1_CLONES_PER_SUBSIM, S1_INCLINATION_BAND_DEG,
    S1_Q_BAND_100MA_AU, S1_Q_BAND_1MA_AU, S1_RECLONE_EPS, S1_RECLONE_FRACTION, S1_RECLONE_MIN_A_AU,
    S1_SPAN_YR, S1_SUBSIMS, TIME_STEP_DAYS,
};
use crate::sim::{
    parallel_map, planets_at_table1_epoch, steps_per_output, System, DEFAULT_THREADS,
};

/// Uranus's semi-major axis (AU), the inner edge of the paper's long-lived
/// polar region ("a_Uranus <~ a <~ a_Neptune", Section 3).
pub const A_URANUS_AU: f64 = 19.2184;

/// Settings of an S1 run.
#[derive(Debug, Clone)]
pub struct S1Config {
    pub n_subsims: usize,
    pub clones_per_subsim: usize,
    /// Backward span (years).
    pub span_yr: f64,
    /// Times (years before the epoch) at which all live orbits are recorded.
    pub snapshot_times_yr: Vec<f64>,
    /// Apply the paper's re-cloning rule.
    pub reclone: bool,
    /// Integration step (days); the paper's is 100.
    pub dt_days: f64,
    /// Log each sub-simulation's live count to stderr every 5 Ma.
    pub progress: bool,
    pub seed: u64,
    pub threads: usize,
}

impl S1Config {
    /// The paper's run: 62 x 100 clones, 100 Ma, snapshots at the three
    /// epochs of Fig. 1.
    pub fn paper() -> Self {
        Self {
            n_subsims: S1_SUBSIMS,
            clones_per_subsim: S1_CLONES_PER_SUBSIM,
            span_yr: S1_SPAN_YR,
            snapshot_times_yr: vec![1.0e4, 1.0e6, 1.0e8],
            reclone: true,
            dt_days: TIME_STEP_DAYS,
            progress: false,
            seed: 514_107,
            threads: DEFAULT_THREADS,
        }
    }
}

/// One recorded orbit: heliocentric osculating a (AU), e, i (deg).
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Orbit {
    pub a: f64,
    pub e: f64,
    pub i_deg: f64,
}

impl Orbit {
    fn from_elements(el: &OrbitalElements) -> Self {
        Self {
            a: el.a,
            e: el.e,
            i_deg: el.i * RAD2DEG,
        }
    }

    /// Bound to the Sun (osculating).
    pub fn bound(&self) -> bool {
        self.a > 0.0 && self.e < 1.0
    }

    pub fn q(&self) -> f64 {
        self.a * (1.0 - self.e)
    }

    /// Inside either Batygin & Brown (2016) region quoted in Section 2.1.
    pub fn in_bb16_region(&self) -> bool {
        let (a, q, i) = (self.a, self.q(), self.i_deg);
        let in_a = (30.0..=100.0).contains(&a);
        in_a && (((6.0..=40.0).contains(&q) && i <= 120.0)
            || ((6.0..=12.0).contains(&q) && (130.0..=170.0).contains(&i)))
    }

    /// The paper's long-lived polar region: polar corridor, e <~ 0.5,
    /// a between Uranus and Neptune.
    pub fn in_polar_ice_giant_region(&self) -> bool {
        (POLAR_CORRIDOR_DEG.0..POLAR_CORRIDOR_DEG.1).contains(&self.i_deg)
            && self.e <= 0.5
            && (A_URANUS_AU..=A_NEPTUNE_AU).contains(&self.a)
    }

    /// The comparison region: same semi-major axes, retrograde within 30 deg
    /// of the ecliptic (where the clones start).
    pub fn in_retrograde_ecliptic_region(&self) -> bool {
        self.i_deg >= 150.0 && (A_URANUS_AU..=A_NEPTUNE_AU).contains(&self.a)
    }
}

/// All live orbits at one output time.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Snapshot {
    pub time_yr: f64,
    pub orbits: Vec<Orbit>,
}

/// The paper's Section 2.1 statements as fractions of the live, bound
/// particles of a snapshot.
#[derive(Debug, Clone, Copy)]
pub struct SnapshotStats {
    pub time_yr: f64,
    /// Live particles (bound or not).
    pub live: usize,
    /// Live particles on bound orbits; the denominators below.
    pub bound: usize,
    /// 5 <= q <= 10 AU.
    pub frac_q_5_10: f64,
    /// 5 <= q <= 20 AU.
    pub frac_q_5_20: f64,
    /// Bound particles with a > a_Neptune ("as they move outwards").
    pub outer: usize,
    /// 5 <= q <= 10 AU among those with a > a_Neptune.
    pub outer_frac_q_5_10: f64,
    /// 5 <= q <= 20 AU among those with a > a_Neptune.
    pub outer_frac_q_5_20: f64,
    /// Median perihelion (AU) of those with a > a_Neptune.
    pub outer_median_q_au: f64,
    /// q < 10 AU: inside Saturn's line of constant perihelion in Fig. 1.
    pub frac_q_below_10: f64,
    /// 90 <= i <= 135 deg.
    pub frac_i_90_135: f64,
    /// i < 90 deg (flipped prograde).
    pub frac_prograde: f64,
    /// i > 135 deg (still in the retrograde plane).
    pub frac_i_above_135: f64,
    /// 70 <= i < 110 deg.
    pub frac_polar_corridor: f64,
    /// a > a_Neptune.
    pub frac_trans_neptunian: f64,
    /// Inside a Batygin & Brown (2016) region.
    pub frac_bb16_region: f64,
    pub median_a_au: f64,
    pub median_q_au: f64,
    pub median_i_deg: f64,
    pub i_quartiles_deg: (f64, f64),
}

fn quantile(sorted: &[f64], p: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    let x = p * (sorted.len() - 1) as f64;
    let lo = x.floor() as usize;
    let hi = x.ceil() as usize;
    sorted[lo] + (sorted[hi] - sorted[lo]) * (x - lo as f64)
}

fn sorted_by<F: Fn(&Orbit) -> f64>(orbits: &[&Orbit], f: F) -> Vec<f64> {
    let mut values: Vec<f64> = orbits.iter().map(|o| f(o)).collect();
    values.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
    values
}

impl Snapshot {
    pub fn stats(&self) -> SnapshotStats {
        let bound: Vec<&Orbit> = self.orbits.iter().filter(|o| o.bound()).collect();
        let frac = |pred: &dyn Fn(&Orbit) -> bool| -> f64 {
            bound.iter().filter(|o| pred(o)).count() as f64 / bound.len() as f64
        };
        let outer: Vec<&Orbit> = bound
            .iter()
            .copied()
            .filter(|o| o.a > A_NEPTUNE_AU)
            .collect();
        let outer_frac = |band: (f64, f64)| -> f64 {
            outer
                .iter()
                .filter(|o| (band.0..=band.1).contains(&o.q()))
                .count() as f64
                / outer.len() as f64
        };
        let a = sorted_by(&bound, |o| o.a);
        let q = sorted_by(&bound, |o| o.q());
        let i = sorted_by(&bound, |o| o.i_deg);
        SnapshotStats {
            time_yr: self.time_yr,
            live: self.orbits.len(),
            bound: bound.len(),
            frac_q_5_10: frac(&|o| (S1_Q_BAND_1MA_AU.0..=S1_Q_BAND_1MA_AU.1).contains(&o.q())),
            frac_q_5_20: frac(&|o| (S1_Q_BAND_100MA_AU.0..=S1_Q_BAND_100MA_AU.1).contains(&o.q())),
            outer: outer.len(),
            outer_frac_q_5_10: outer_frac(S1_Q_BAND_1MA_AU),
            outer_frac_q_5_20: outer_frac(S1_Q_BAND_100MA_AU),
            outer_median_q_au: quantile(&sorted_by(&outer, |o| o.q()), 0.5),
            frac_q_below_10: frac(&|o| o.q() < S1_Q_BAND_1MA_AU.1),
            frac_i_90_135: frac(&|o| {
                (S1_INCLINATION_BAND_DEG.0..=S1_INCLINATION_BAND_DEG.1).contains(&o.i_deg)
            }),
            frac_prograde: frac(&|o| o.i_deg < 90.0),
            frac_i_above_135: frac(&|o| o.i_deg > S1_INCLINATION_BAND_DEG.1),
            frac_polar_corridor: frac(&|o| {
                (POLAR_CORRIDOR_DEG.0..POLAR_CORRIDOR_DEG.1).contains(&o.i_deg)
            }),
            frac_trans_neptunian: frac(&|o| o.a > A_NEPTUNE_AU),
            frac_bb16_region: frac(&|o| o.in_bb16_region()),
            median_a_au: quantile(&a, 0.5),
            median_q_au: quantile(&q, 0.5),
            median_i_deg: quantile(&i, 0.5),
            i_quartiles_deg: (quantile(&i, 0.25), quantile(&i, 0.75)),
        }
    }
}

/// Time spent in a region of (a, e, i), in the sense of the paper's Fig. 3:
/// total particle-time at the 10 ka outputs divided by the number of distinct
/// trajectories that were ever recorded there.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct Residence {
    pub outputs: u64,
    pub visitors: u64,
}

impl Residence {
    /// Average time spent per visiting trajectory (years).
    pub fn mean_time_yr(&self) -> f64 {
        if self.visitors == 0 {
            0.0
        } else {
            self.outputs as f64 * OUTPUT_INTERVAL_YR / self.visitors as f64
        }
    }

    fn add(&mut self, other: &Residence) {
        self.outputs += other.outputs;
        self.visitors += other.visitors;
    }
}

/// Result of an S1 run.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct S1Result {
    pub snapshots: Vec<Snapshot>,
    /// Removal time (years, 10 ka resolution) of each ORIGINAL clone that was
    /// removed before the end.
    pub removal_times_yr: Vec<f64>,
    /// Original clones still present at the end.
    pub original_survivors: usize,
    /// Original clones.
    pub originals: usize,
    /// Originals plus all replicas ever made: the paper's "final number of
    /// particles".
    pub trajectories: usize,
    /// Number of times a sub-simulation was refilled.
    pub reclone_events: usize,
    /// Output times at which a sub-simulation was below the re-cloning
    /// threshold but had no survivor with a >= 100 AU to replicate.
    pub reclone_starved_outputs: usize,
    pub ejected: usize,
    pub hit_sun: usize,
    pub polar_ice_giant: Residence,
    pub retrograde_ecliptic: Residence,
    pub bs_failures: usize,
    pub span_yr: f64,
}

impl S1Result {
    /// Median dynamical lifetime of the original clones (years), or `None` if
    /// more than half are still present at the end.
    pub fn median_lifetime_yr(&self) -> Option<f64> {
        if 2 * self.removal_times_yr.len() < self.originals {
            return None;
        }
        let mut times = self.removal_times_yr.clone();
        times.sort_by(|a, b| a.partial_cmp(b).expect("finite"));
        // The lower median: the ceil(N/2)-th removal.
        Some(times[self.originals.div_ceil(2) - 1])
    }

    /// Fraction of original clones still present at `time_yr`.
    pub fn original_survival_fraction(&self, time_yr: f64) -> f64 {
        let removed = self
            .removal_times_yr
            .iter()
            .filter(|&&t| t <= time_yr)
            .count();
        1.0 - removed as f64 / self.originals as f64
    }

    pub fn snapshot(&self, time_yr: f64) -> Option<&Snapshot> {
        self.snapshots
            .iter()
            .find(|s| (s.time_yr - time_yr).abs() < 0.5 * OUTPUT_INTERVAL_YR)
    }
}

struct SubsimOutput {
    snapshots: Vec<Snapshot>,
    removal_times_yr: Vec<f64>,
    original_survivors: usize,
    trajectories: usize,
    reclone_events: usize,
    reclone_starved_outputs: usize,
    ejected: usize,
    hit_sun: usize,
    polar_ice_giant: Residence,
    retrograde_ecliptic: Residence,
    bs_failures: usize,
}

/// Run S1.
pub fn run_s1(config: &S1Config) -> S1Result {
    let planets = planets_at_table1_epoch();
    let outputs = parallel_map(config.n_subsims, config.threads, |index| {
        run_subsim(config, index, &planets)
    });

    let mut result = S1Result {
        snapshots: config
            .snapshot_times_yr
            .iter()
            .map(|&time_yr| Snapshot {
                time_yr,
                orbits: Vec::new(),
            })
            .collect(),
        removal_times_yr: Vec::new(),
        original_survivors: 0,
        originals: config.n_subsims * config.clones_per_subsim,
        trajectories: 0,
        reclone_events: 0,
        reclone_starved_outputs: 0,
        ejected: 0,
        hit_sun: 0,
        polar_ice_giant: Residence::default(),
        retrograde_ecliptic: Residence::default(),
        bs_failures: 0,
        span_yr: config.span_yr,
    };
    for out in outputs {
        for (total, part) in result.snapshots.iter_mut().zip(out.snapshots) {
            total.orbits.extend(part.orbits);
        }
        result.removal_times_yr.extend(out.removal_times_yr);
        result.original_survivors += out.original_survivors;
        result.trajectories += out.trajectories;
        result.reclone_events += out.reclone_events;
        result.reclone_starved_outputs += out.reclone_starved_outputs;
        result.ejected += out.ejected;
        result.hit_sun += out.hit_sun;
        result.polar_ice_giant.add(&out.polar_ice_giant);
        result.retrograde_ecliptic.add(&out.retrograde_ecliptic);
        result.bs_failures += out.bs_failures;
    }
    result
}

fn run_subsim(config: &S1Config, index: usize, planets: &[MassiveBody]) -> SubsimOutput {
    let n = config.clones_per_subsim;
    let mut rng = StdRng::seed_from_u64(config.seed.wrapping_add(1_000_003 * index as u64));
    let clones = draw_clones(n, &mut rng);
    let mut system = System::new(
        planets.to_vec(),
        &clones,
        true,
        config.dt_days,
        RADIUS_SUN_AU,
        vec![],
    );

    // Per-slot bookkeeping; a slot is reused when its particle is replaced.
    let mut live = vec![true; n];
    let mut original = vec![true; n];
    let mut visited_polar = vec![false; n];
    let mut visited_retro = vec![false; n];

    let mut out = SubsimOutput {
        snapshots: config
            .snapshot_times_yr
            .iter()
            .map(|&time_yr| Snapshot {
                time_yr,
                orbits: Vec::new(),
            })
            .collect(),
        removal_times_yr: Vec::new(),
        original_survivors: 0,
        trajectories: n,
        reclone_events: 0,
        reclone_starved_outputs: 0,
        ejected: 0,
        hit_sun: 0,
        polar_ice_giant: Residence::default(),
        retrograde_ecliptic: Residence::default(),
        bs_failures: 0,
    };

    let n_outputs = (config.span_yr / OUTPUT_INTERVAL_YR).round() as usize;
    let threshold = S1_RECLONE_FRACTION * n as f64;
    for output in 1..=n_outputs {
        if !live.iter().any(|&l| l) {
            break;
        }
        system.advance(steps_per_output(config.dt_days));
        let time_yr = output as f64 * OUTPUT_INTERVAL_YR;

        // Removals since the last output.
        for k in 0..n {
            if live[k] && !system.active[k] {
                live[k] = false;
                // Unresolved encounters are counted by the system itself.
                if !system.unresolved[k] {
                    if system.distance(k) > 1.0 {
                        out.ejected += 1;
                    } else {
                        out.hit_sun += 1;
                    }
                }
                if original[k] {
                    out.removal_times_yr.push(time_yr);
                }
            }
        }

        // Orbits of the live particles.
        let elements: Vec<Option<OrbitalElements>> = (0..n)
            .map(|k| live[k].then(|| system.elements(k)))
            .collect();
        let snapshot = out
            .snapshots
            .iter_mut()
            .find(|s| (s.time_yr - time_yr).abs() < 0.5 * OUTPUT_INTERVAL_YR);
        let mut recorded = Vec::new();
        for (k, el) in elements.iter().enumerate() {
            let Some(el) = el else { continue };
            let orbit = Orbit::from_elements(el);
            if orbit.bound() {
                if orbit.in_polar_ice_giant_region() {
                    out.polar_ice_giant.outputs += 1;
                    if !visited_polar[k] {
                        visited_polar[k] = true;
                        out.polar_ice_giant.visitors += 1;
                    }
                }
                if orbit.in_retrograde_ecliptic_region() {
                    out.retrograde_ecliptic.outputs += 1;
                    if !visited_retro[k] {
                        visited_retro[k] = true;
                        out.retrograde_ecliptic.visitors += 1;
                    }
                }
            }
            recorded.push(orbit);
        }
        if let Some(snapshot) = snapshot {
            snapshot.orbits = recorded;
        }

        // The paper's re-cloning rule (footnote 2).
        let n_live = live.iter().filter(|&&l| l).count();
        if config.progress && output.is_multiple_of(500) {
            eprintln!(
                "S1 sub-simulation {index}: {time_yr:.2e} yr, {n_live} live, {} trajectories",
                out.trajectories
            );
        }
        if config.reclone && output < n_outputs && (n_live as f64) < threshold {
            let parents: Vec<OrbitalElements> = elements
                .iter()
                .flatten()
                .filter(|el| el.e < 1.0 && el.a >= S1_RECLONE_MIN_A_AU)
                .copied()
                .collect();
            if parents.is_empty() {
                out.reclone_starved_outputs += 1;
            } else {
                out.reclone_events += 1;
                for k in 0..n {
                    if !live[k] {
                        let parent = &parents[rng.gen_range(0..parents.len())];
                        let replica = perturbed_replica(parent, S1_RECLONE_EPS, &mut rng);
                        system.set_particle(k, &replica);
                        live[k] = true;
                        original[k] = false;
                        visited_polar[k] = false;
                        visited_retro[k] = false;
                        out.trajectories += 1;
                    }
                }
            }
        }
    }

    out.original_survivors = (0..n).filter(|&k| live[k] && original[k]).count();
    out.bs_failures = system.bs_failures;
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn orbit(a: f64, e: f64, i_deg: f64) -> Orbit {
        Orbit { a, e, i_deg }
    }

    #[test]
    fn regions_follow_the_papers_definitions() {
        // Section 2.1: 30-100 AU, q 6-40 AU, i <= 120 deg.
        assert!(orbit(60.0, 0.6, 100.0).in_bb16_region());
        // Retrograde branch needs q <= 12 AU.
        assert!(orbit(60.0, 0.85, 150.0).in_bb16_region());
        assert!(!orbit(60.0, 0.6, 150.0).in_bb16_region());
        assert!(!orbit(200.0, 0.9, 100.0).in_bb16_region());
        // Section 3: e <~ 0.5, i ~ 90 deg, a_U <~ a <~ a_N.
        assert!(orbit(25.0, 0.2, 95.0).in_polar_ice_giant_region());
        assert!(!orbit(25.0, 0.7, 95.0).in_polar_ice_giant_region());
        assert!(!orbit(25.0, 0.2, 110.0).in_polar_ice_giant_region());
        assert!(orbit(25.0, 0.6, 163.0).in_retrograde_ecliptic_region());
    }

    #[test]
    fn stats_use_bound_orbits_only() {
        let snapshot = Snapshot {
            time_yr: 1.0e6,
            orbits: vec![
                orbit(40.0, 0.8, 100.0),
                orbit(50.0, 0.5, 60.0),
                orbit(-30.0, 1.2, 100.0),
            ],
        };
        let stats = snapshot.stats();
        assert_eq!(stats.live, 3);
        assert_eq!(stats.bound, 2);
        assert_eq!(stats.frac_q_5_10, 0.5);
        assert_eq!(stats.frac_i_90_135, 0.5);
        assert_eq!(stats.frac_prograde, 0.5);
        assert_eq!(stats.frac_trans_neptunian, 1.0);
        assert_eq!(stats.median_a_au, 45.0);
    }

    #[test]
    fn residence_is_time_per_visitor() {
        let residence = Residence {
            outputs: 30,
            visitors: 4,
        };
        assert_eq!(residence.mean_time_yr(), 75_000.0);
    }
}
