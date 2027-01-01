//! Counting a simulated system into the paper's populations.
//!
//! Table 1 targets are semimajor-axis ranges: scattered disk 50–250 au,
//! Fernández cloud 250–5000 au, inner Oort 5000–15,000 au, outer Oort
//! 15,000–200,000 au; sources are 4–10, 10–20 and 20–30 au. Scattering and
//! detached SDOs are 60 < a < 500 au with q < 35 au and q > 35 au (Sect. 1);
//! the K-S comparisons use 35 < q < 50 au (Sect. 3).

use crate::nbody::{elements_of, orbit_of, System};

/// Table 1 target ranges in semimajor axis, au.
pub const TARGETS_AU: [(f64, f64); 4] = [
    (50.0, 250.0),
    (250.0, 5000.0),
    (5000.0, 15_000.0),
    (15_000.0, 200_000.0),
];

/// Table 1 source zones, au: whole range, J/S zone, U/N zone, outer disk.
pub const SOURCES_AU: [(f64, f64); 4] = [(4.0, 30.0), (4.0, 10.0), (10.0, 20.0), (20.0, 30.0)];

/// Perihelion distance separating scattering from detached orbits, au.
pub const DETACHED_Q_MIN_AU: f64 = 35.0;
/// Upper perihelion distance of the detached SDOs compared with DES, au.
pub const DETACHED_Q_MAX_AU: f64 = 50.0;
/// Semimajor-axis range of the SDOs considered, au (Sect. 1).
pub const SDO_A_MIN_AU: f64 = 60.0;
pub const SDO_A_MAX_AU: f64 = 500.0;

/// Implantation percentages of one model, indexed `[target][source]`.
#[derive(Debug, Clone, Default)]
pub struct Census {
    /// Planetesimals that started in each source zone.
    pub n_source: [usize; 4],
    /// Bodies in each target range, any perihelion distance, percent of the
    /// source.
    pub all_pct: [[f64; 4]; 4],
    /// Bodies in each target range with q > 35 au (decoupled from Neptune),
    /// percent of the source.
    pub decoupled_pct: [[f64; 4]; 4],
    /// Bodies still bound and inside the removal radius, percent.
    pub surviving_pct: [f64; 4],
}

/// Count `system` into Table 1's targets and sources.
pub fn census(system: &System) -> Census {
    // Counts are accumulated in the percentage fields and scaled at the end.
    let mut c = Census::default();
    for k in 0..system.particles.len() {
        let orbit = orbit_of(system, k);
        for (s, &(lo, hi)) in SOURCES_AU.iter().enumerate() {
            if system.a0[k] < lo || system.a0[k] >= hi {
                continue;
            }
            c.n_source[s] += 1;
            let Some((a, q, _)) = orbit else { continue };
            c.surviving_pct[s] += 1.0;
            for (t, &(a_lo, a_hi)) in TARGETS_AU.iter().enumerate() {
                if a >= a_lo && a < a_hi {
                    c.all_pct[t][s] += 1.0;
                    if q > DETACHED_Q_MIN_AU {
                        c.decoupled_pct[t][s] += 1.0;
                    }
                }
            }
        }
    }
    for (s, &n) in c.n_source.iter().enumerate() {
        let scale = 100.0 / n.max(1) as f64;
        c.surviving_pct[s] *= scale;
        for row in c.all_pct.iter_mut().chain(c.decoupled_pct.iter_mut()) {
            row[s] *= scale;
        }
    }
    c
}

/// One simulated body: semimajor axis (au), perihelion distance (au),
/// eccentricity, inclination and argument of perihelion (rad).
#[derive(Debug, Clone, Copy)]
pub struct Body {
    pub a: f64,
    pub q: f64,
    pub e: f64,
    pub incl: f64,
    pub argp: f64,
}

/// Every bound body of `system` with `a_min < a < a_max` and
/// `q_min < q < q_max`.
pub fn select(system: &System, a_range: (f64, f64), q_range: (f64, f64)) -> Vec<Body> {
    (0..system.particles.len())
        .filter_map(|k| {
            let el = elements_of(system, k)?;
            let q = el.a * (1.0 - el.e);
            (el.a > a_range.0 && el.a < a_range.1 && q > q_range.0 && q < q_range.1).then_some(
                Body {
                    a: el.a,
                    q,
                    e: el.e,
                    incl: el.i,
                    argp: el.omega,
                },
            )
        })
        .collect()
}

/// Detached SDOs of `system` in the paper's comparison box:
/// 60 < a < `a_max` au, 35 < q < 50 au.
pub fn detached_sdos(system: &System, a_max: f64) -> Vec<Body> {
    select(
        system,
        (SDO_A_MIN_AU, a_max),
        (DETACHED_Q_MIN_AU, DETACHED_Q_MAX_AU),
    )
}
