//! The uniform Monte Carlo random search of Sect. 2.1 and Appendices A–B.
//!
//! Each trial draws one random planetary orbit from Eq. (A.4) and one set of
//! 39 synthetic ETNOs from Eq. (B.1), counts the synthetic ETNOs with at least
//! one mutual nodal distance below the experiment's threshold, and keeps the
//! planetary orbit when that count is at least [`MIN_ENCOUNTERS`].

use p9_core::constants::DEG2RAD;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rand_distr::StandardNormal;
use rayon::prelude::*;

use crate::data::EtnoB1;
use crate::nodal::{mutual_nodal_distances, NodalOrbit};

/// A planetary orbit is recorded when at least this many synthetic ETNOs have
/// a mutual nodal distance under the threshold (Sect. 2.1, "count was ≥ 5").
pub const MIN_ENCOUNTERS: u32 = 5;

/// Outer edge of the pericentre range, `q_p ∈ (x, 1000 − x)` read as
/// `q_p = x + (1000 − x) r₁` in Eq. (A.4), i.e. `q_p ∈ (x, 1000)` AU.
pub const Q_MAX_AU: f64 = 1000.0;
/// `e_p = 0.9 r₂` (Eq. A.4).
pub const E_MAX: f64 = 0.9;
/// `i_p = 80° r₃` (Eq. A.4).
pub const I_MAX_DEG: f64 = 80.0;

/// Number of pre-drawn synthetic ETNO sets each trial picks from.
///
/// The paper draws a fresh set for each trial. Re-drawing 39×5 Gaussians per
/// trial costs more than the nodal geometry, so we pre-draw a pool and pick a
/// set uniformly at random per trial. Almost all Table B.1 uncertainties are
/// far below the 5–10 AU thresholds; the pool samples the few wide ones
/// (2003 SS422, 2013 FS28, 2014 FE72, 2018 VM35) 4096 times each.
pub const SYNTHETIC_POOL: usize = 4096;

/// Trials per parallel work unit (each with its own seeded generator).
const CHUNK: u64 = 1 << 20;

/// One experiment of Fig. 1 / Appendix E: pericentre floor `x` and the nodal
/// distance threshold used with it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Experiment {
    pub q_min_au: f64,
    pub threshold_au: f64,
}

/// A recorded planetary orbit (angles in degrees) and its encounter count.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlanetOrbit {
    pub a: f64,
    pub e: f64,
    pub i_deg: f64,
    pub node_deg: f64,
    pub peri_deg: f64,
    pub count: u32,
}

/// Result of a random search.
#[derive(Debug, Clone)]
pub struct SearchOutcome {
    pub trials: u64,
    pub hits: Vec<PlanetOrbit>,
}

/// Medians (a AU, e, i°, Ω°, ω°) of the recorded orbits, the central values
/// of Table 1.
pub fn medians(hits: &[PlanetOrbit]) -> [f64; 5] {
    let col = |f: fn(&PlanetOrbit) -> f64| quantile(&hits.iter().map(f).collect::<Vec<_>>(), 0.5);
    [
        col(|h| h.a),
        col(|h| h.e),
        col(|h| h.i_deg),
        col(|h| h.node_deg),
        col(|h| h.peri_deg),
    ]
}

impl SearchOutcome {
    /// Number of recorded orbits rescaled to `trials` trials (the paper ran
    /// 2×10¹⁰ per experiment).
    pub fn hits_scaled_to(&self, trials: f64) -> f64 {
        self.hits.len() as f64 * trials / self.trials as f64
    }
}

/// One synthetic ETNO from Eq. (B.1): each element is the Table B.1 value plus
/// σ times a standard Gaussian. Draws with `a ≤ 0` or `e ∉ [0, 1)` are
/// re-drawn (the paper does not say how it treats them; only the poorly
/// determined 2003 SS422 and 2013 FS28 produce them at a noticeable rate).
pub fn synthetic_etno(row: &EtnoB1, rng: &mut impl Rng) -> NodalOrbit {
    loop {
        let mut g = || rng.sample::<f64, _>(StandardNormal);
        let a = row.a + row.sigma_a * g();
        let e = row.e + row.sigma_e * g();
        let i = row.i_deg + row.sigma_i_deg * g();
        let node = row.node_deg + row.sigma_node_deg * g();
        let peri = row.peri_deg + row.sigma_peri_deg * g();
        if a > 0.0 && (0.0..1.0).contains(&e) {
            return NodalOrbit::new(a, e, i * DEG2RAD, node * DEG2RAD, peri * DEG2RAD);
        }
    }
}

/// A pool of [`SYNTHETIC_POOL`] synthetic ETNO sets drawn from `rows`.
pub fn synthetic_pool(rows: &[EtnoB1], seed: u64) -> Vec<Vec<NodalOrbit>> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..SYNTHETIC_POOL)
        .map(|_| rows.iter().map(|r| synthetic_etno(r, &mut rng)).collect())
        .collect()
}

/// A random planetary orbit from Eq. (A.4) for pericentre floor `q_min_au`.
pub fn random_planet(q_min_au: f64, rng: &mut impl Rng) -> PlanetOrbit {
    let q = q_min_au + (Q_MAX_AU - q_min_au) * rng.gen::<f64>();
    let e = E_MAX * rng.gen::<f64>();
    PlanetOrbit {
        a: q / (1.0 - e),
        e,
        i_deg: I_MAX_DEG * rng.gen::<f64>(),
        node_deg: 360.0 * rng.gen::<f64>(),
        peri_deg: 360.0 * rng.gen::<f64>(),
        count: 0,
    }
}

/// Number of orbits in `set` with at least one mutual nodal distance to
/// `planet` below `threshold_au` (in absolute value).
pub fn encounter_count(planet: &NodalOrbit, set: &[NodalOrbit], threshold_au: f64) -> u32 {
    set.iter()
        .filter(|s| {
            mutual_nodal_distances(s, planet)
                .is_some_and(|(p, m)| p.abs() < threshold_au || m.abs() < threshold_au)
        })
        .count() as u32
}

/// Run `trials` random planetary orbits of `exp` against synthetic sets drawn
/// from `rows`. Deterministic in `seed` (parallel over fixed-size chunks).
pub fn random_search(exp: Experiment, rows: &[EtnoB1], trials: u64, seed: u64) -> SearchOutcome {
    let pool = synthetic_pool(rows, seed);
    let chunks = trials.div_ceil(CHUNK);
    let hits = (0..chunks)
        .into_par_iter()
        .flat_map_iter(|c| {
            let n = CHUNK.min(trials - c * CHUNK);
            let mut rng = StdRng::seed_from_u64(seed ^ (c + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let mut found = Vec::new();
            for _ in 0..n {
                let mut planet = random_planet(exp.q_min_au, &mut rng);
                let set = &pool[rng.gen_range(0..pool.len())];
                let orbit = NodalOrbit::new(
                    planet.a,
                    planet.e,
                    planet.i_deg * DEG2RAD,
                    planet.node_deg * DEG2RAD,
                    planet.peri_deg * DEG2RAD,
                );
                planet.count = encounter_count(&orbit, set, exp.threshold_au);
                if planet.count >= MIN_ENCOUNTERS {
                    found.push(planet);
                }
            }
            found
        })
        .collect();
    SearchOutcome { trials, hits }
}

/// The `p`-quantile (0–1) of `values` by linear interpolation; NaN if empty.
pub fn quantile(values: &[f64], p: f64) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    let mut v = values.to_vec();
    v.sort_by(f64::total_cmp);
    let pos = p * (v.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    v[lo] + (v[hi] - v[lo]) * (pos - lo as f64)
}
