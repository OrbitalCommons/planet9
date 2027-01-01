//! How unusual is a pair with poles within 5° and perihelia within 15°?
//! (Sects. 2.2 and 2.4.)
//!
//! Three estimates:
//!
//! 1. [`pair_count_p_value`]: 2 of the C(28, 2) = 378 pairs of known ETNOs
//!    meet both cuts (Sect. 2.4).
//! 2. [`isotropic_pair_probability`]: orbit orientations drawn isotropically
//!    (the setting of Bogart & Noerdlinger 1982, whose eq. 1b the paper
//!    applies in Sect. 2.2). We do not have eq. 1b; we derive the same
//!    quantity: two isotropic poles lie within X of each other with
//!    probability (1 − cos X)/2, and once the planes nearly coincide the two
//!    perihelion directions are independent uniform angles in that plane, so
//!    they lie within Y with probability Y/180°.
//! 3. [`synthetic_population`] + [`pair_fractions`]: the Sect. 2.2 Monte Carlo.
//!    Orbits uniform in a ∈ (150, 800) AU, e ∈ (0.70, 0.95), i ∈ (0, 55)°,
//!    Ω, ω ∈ (0, 360)°; kept if perigee < 90 AU, q > 30 AU and |δ| < 24°.
//!
//! # The selection, as specified
//!
//! Sect. 2.2 calls its generator "a model similar to the one described by"
//! de la Fuente Marcos & de la Fuente Marcos (2014, arXiv:1406.0715). That
//! paper's Sect. 2 states the two details Sect. 2.2 leaves out: "Both, the
//! test and Earth's orbit are sampled in phase space until the minimal
//! distance or perigee is found (that is sometimes but not always near
//! perihelion due to the relative geometry of the orbits)", and the
//! declination is that of the test orbit "at perigee". So a synthetic orbit
//! has no epoch and no mean anomaly: it is represented by the one point of
//! closest approach between the two orbits, and both the 90 AU cut and the
//! |δ| < 24° cut are applied there, to the geocentric distance and the
//! geocentric equatorial declination. [`perigee`] does that search and
//! [`Epoch::Perigee`] applies it; it is the adopted selection.
//!
//! Only the method was taken from arXiv:1406.0715 (its text; it has no code).
//! Its own ranges (a to 600 AU, e to 0.99, i to 90°) are replaced by the
//! Sect. 2.2 ones. Earth's orbit is not specified in either paper; we use
//! its J2000 mean Keplerian ellipse ([`EARTH_A_AU`], [`EARTH_E`],
//! [`EARTH_PERIHELION_LONGITUDE_DEG`]) in the ecliptic plane.
//!
//! [`Epoch::Random`] (a uniformly drawn mean anomaly, heliocentric distance
//! and declination) was the selection this crate used before the 2014
//! description was read; it and [`Epoch::Perihelion`] are kept as variants to
//! show how little the answer depends on the choice.

use nalgebra::Vector3;
use p9_core::analysis::poles::pole_vector;
use p9_core::constants::{DEG2RAD, GM_SUN, RAD2DEG};
use p9_core::coords::sky::{angular_distance, ecliptic_vec_declination};
use p9_core::types::OrbitalElements;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

/// Pole-separation cut (deg) used throughout Sects. 2.2 and 2.4.
pub const POLE_CUT_DEG: f64 = 5.0;
/// Perihelion-direction cut (deg).
pub const PERIHELION_CUT_DEG: f64 = 15.0;

/// Number of distinct pairs among `n` objects.
pub fn pair_count(n: u64) -> u64 {
    n * (n - 1) / 2
}

/// Sect. 2.4 p-value: `k` qualifying pairs among the pairs of `n` ETNOs.
pub fn pair_count_p_value(k: u64, n: u64) -> f64 {
    k as f64 / pair_count(n) as f64
}

/// Probability that two isotropically oriented orbits have poles within
/// `x_deg` and perihelion directions within `y_deg` (see module doc).
pub fn isotropic_pair_probability(x_deg: f64, y_deg: f64) -> f64 {
    let p_pole = (1.0 - (x_deg * DEG2RAD).cos()) / 2.0;
    let p_peri = y_deg / 180.0;
    p_pole * p_peri
}

/// Sect. 2.2 ranges of the synthetic population.
pub const A_RANGE_AU: (f64, f64) = (150.0, 800.0);
pub const E_RANGE: (f64, f64) = (0.70, 0.95);
pub const I_RANGE_DEG: (f64, f64) = (0.0, 55.0);
pub const MAX_DISTANCE_AU: f64 = 90.0;
pub const MIN_Q_AU: f64 = 30.0;
pub const MAX_ABS_DEC_DEG: f64 = 24.0;

/// Orientation of one surviving synthetic orbit.
#[derive(Debug, Clone, Copy)]
pub struct Oriented {
    pub pole: Vector3<f64>,
    pub perihelion: Vector3<f64>,
}

/// Synthetic population and its selection bookkeeping.
#[derive(Debug, Clone)]
pub struct Population {
    pub survivors: Vec<Oriented>,
    /// Orbits drawn in total.
    pub drawn: u64,
    /// Orbits passing the [`MAX_DISTANCE_AU`] cut (before the q and δ cuts).
    pub within_distance: u64,
}

impl Population {
    /// Fraction of the distance-selected orbits that also pass q > 30 AU and
    /// |δ| < 24°.
    pub fn q_dec_pass_fraction(&self) -> f64 {
        self.survivors.len() as f64 / self.within_distance as f64
    }

    /// Fraction of all drawn orbits that pass every cut.
    pub fn survivor_fraction(&self) -> f64 {
        self.survivors.len() as f64 / self.drawn as f64
    }
}

/// Where the 90 AU and |δ| < 24° cuts are applied.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Epoch {
    /// At perigee, the closest approach of the test orbit and Earth's orbit
    /// (arXiv:1406.0715 Sect. 2): geocentric distance and geocentric
    /// declination. The specified selection.
    Perigee,
    /// Variant: at a uniformly drawn mean anomaly (object seen wherever it is
    /// now), heliocentric distance and declination.
    Random,
    /// Variant: at perihelion, heliocentric ("perigee < 90 AU" then reads as
    /// q < 90 AU).
    Perihelion,
}

/// Earth's J2000 mean orbit (Standish's "Keplerian elements for approximate
/// positions of the major planets", JPL Solar System Dynamics, Earth-Moon
/// barycentre at J2000): semi-major axis (AU), eccentricity and longitude of
/// perihelion (deg). The 0.00002° inclination to the J2000 ecliptic is
/// dropped.
pub const EARTH_A_AU: f64 = 1.000_002_61;
pub const EARTH_E: f64 = 0.016_711_23;
pub const EARTH_PERIHELION_LONGITUDE_DEG: f64 = 102.937_681_93;

/// Heliocentric position of Earth at ecliptic longitude `lon` (rad).
fn earth_position(lon: f64) -> Vector3<f64> {
    let f = lon - EARTH_PERIHELION_LONGITUDE_DEG * DEG2RAD;
    let r = EARTH_A_AU * (1.0 - EARTH_E * EARTH_E) / (1.0 + EARTH_E * f.cos());
    Vector3::new(r * lon.cos(), r * lon.sin(), 0.0)
}

/// Golden-section minimum of `f` on `[lo, hi]` after `iterations` steps:
/// (argument, value).
fn golden_min<F: FnMut(f64) -> f64>(mut f: F, lo: f64, hi: f64, iterations: u32) -> (f64, f64) {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let (mut lo, mut hi) = (lo, hi);
    let mut x1 = hi - INV_PHI * (hi - lo);
    let mut x2 = lo + INV_PHI * (hi - lo);
    let (mut f1, mut f2) = (f(x1), f(x2));
    for _ in 0..iterations {
        if f1 < f2 {
            hi = x2;
            (x2, f2) = (x1, f1);
            x1 = hi - INV_PHI * (hi - lo);
            f1 = f(x1);
        } else {
            lo = x1;
            (x1, f1) = (x2, f2);
            x2 = lo + INV_PHI * (hi - lo);
            f2 = f(x2);
        }
    }
    if f1 < f2 {
        (x1, f1)
    } else {
        (x2, f2)
    }
}

/// Closest approach of a test orbit and Earth's orbit.
#[derive(Debug, Clone, Copy)]
pub struct Perigee {
    /// Minimum distance between the two orbits (AU).
    pub distance_au: f64,
    /// Earth-to-object vector at that configuration (AU, ecliptic J2000).
    pub geocentric: Vector3<f64>,
    /// True anomaly of the test orbit there (rad); 0 is perihelion.
    pub true_anomaly: f64,
}

impl Perigee {
    /// Geocentric equatorial declination at perigee (deg).
    pub fn declination_deg(&self) -> f64 {
        ecliptic_vec_declination(&self.geocentric) * RAD2DEG
    }
}

/// Points of the test orbit scanned for the perigee before refinement.
const PERIGEE_SCAN_POINTS: usize = 48;

/// Perigee of an orbit: the minimum over both orbital phases of the distance
/// between a point of the test orbit and a point of Earth's orbit.
///
/// Earth is never more than its aphelion distance Q⊕ from the Sun, so the
/// geocentric distance at heliocentric distance r is at least r − Q⊕ and the
/// perigee is at most q + Q⊕. The minimum therefore lies on the arc with
/// r ≤ q + 2 Q⊕, which is scanned in true anomaly and refined by
/// golden-section; for each test-orbit point the nearest point of Earth's
/// orbit is within e⊕ rad of the point's own ecliptic longitude (valid while
/// the point is more than a few AU from the ecliptic pole axis, as it always
/// is for q > 7 AU and i < 55°) and is found the same way. Requires e > 0.
pub fn perigee(elem: &OrbitalElements) -> Perigee {
    let at_perihelion = OrbitalElements {
        mean_anomaly: 0.0,
        ..*elem
    }
    .to_state_vector(GM_SUN);
    let x_hat = at_perihelion.pos.normalize();
    let y_hat = at_perihelion.vel.normalize();
    let p = elem.semi_latus_rectum();
    let q = elem.a * (1.0 - elem.e);
    let earth_aphelion = EARTH_A_AU * (1.0 + EARTH_E);

    let position = |f: f64| {
        let r = p / (1.0 + elem.e * f.cos());
        (x_hat * f.cos() + y_hat * f.sin()) * r
    };
    // Nearest point of Earth's orbit to `pos`: (Earth longitude, distance).
    let nearest_earth = |pos: &Vector3<f64>| {
        let lon = pos.y.atan2(pos.x);
        golden_min(
            |l| (pos - earth_position(l)).norm(),
            lon - 0.04,
            lon + 0.04,
            12,
        )
    };

    let cos_f_max = ((p / (q + 2.0 * earth_aphelion) - 1.0) / elem.e).clamp(-1.0, 1.0);
    let f_max = cos_f_max.acos();
    let step = 2.0 * f_max / (PERIGEE_SCAN_POINTS - 1) as f64;
    let mut best = (0.0, f64::INFINITY);
    for k in 0..PERIGEE_SCAN_POINTS {
        let f = -f_max + step * k as f64;
        let d = nearest_earth(&position(f)).1;
        if d < best.1 {
            best = (f, d);
        }
    }
    let (f, _) = golden_min(
        |f| nearest_earth(&position(f)).1,
        best.0 - step,
        best.0 + step,
        24,
    );
    let pos = position(f);
    let (lon, distance_au) = nearest_earth(&pos);
    Perigee {
        distance_au,
        geocentric: pos - earth_position(lon),
        true_anomaly: f,
    }
}

/// Whether an orbit passes the distance and declination cuts at `epoch`:
/// (passes the 90 AU cut, passes |δ| < 24° there). `elem.mean_anomaly` is
/// used by [`Epoch::Random`] only.
fn distance_and_declination_cuts(elem: &OrbitalElements, epoch: Epoch) -> (bool, bool) {
    match epoch {
        Epoch::Perigee => {
            // Bounds from Earth's aphelion distance decide the 90 AU cut
            // without the search when they can; the search is then needed
            // only for orbits that can still survive the q cut.
            let q = elem.a * (1.0 - elem.e);
            let earth_aphelion = EARTH_A_AU * (1.0 + EARTH_E);
            if q - earth_aphelion >= MAX_DISTANCE_AU {
                return (false, false);
            }
            if q <= MIN_Q_AU {
                return (true, false);
            }
            let pg = perigee(elem);
            (
                pg.distance_au < MAX_DISTANCE_AU,
                pg.declination_deg().abs() < MAX_ABS_DEC_DEG,
            )
        }
        Epoch::Random | Epoch::Perihelion => {
            let pos = elem.to_state_vector(GM_SUN).pos;
            (
                pos.norm() < MAX_DISTANCE_AU,
                ecliptic_vec_declination(&pos).abs() * RAD2DEG < MAX_ABS_DEC_DEG,
            )
        }
    }
}

/// Draw orbits until `n_survivors` pass the Sect. 2.2 cuts.
pub fn synthetic_population<R: Rng>(n_survivors: usize, epoch: Epoch, rng: &mut R) -> Population {
    let mut survivors = Vec::with_capacity(n_survivors);
    let (mut drawn, mut within_distance) = (0_u64, 0_u64);
    while survivors.len() < n_survivors {
        drawn += 1;
        let elem = OrbitalElements {
            a: rng.gen_range(A_RANGE_AU.0..A_RANGE_AU.1),
            e: rng.gen_range(E_RANGE.0..E_RANGE.1),
            i: rng.gen_range(I_RANGE_DEG.0..I_RANGE_DEG.1) * DEG2RAD,
            omega_big: rng.gen_range(0.0..std::f64::consts::TAU),
            omega: rng.gen_range(0.0..std::f64::consts::TAU),
            mean_anomaly: match epoch {
                Epoch::Random => rng.gen_range(0.0..std::f64::consts::TAU),
                Epoch::Perigee | Epoch::Perihelion => 0.0,
            },
        };
        let (within, dec_ok) = distance_and_declination_cuts(&elem, epoch);
        if !within {
            continue;
        }
        within_distance += 1;
        if elem.a * (1.0 - elem.e) <= MIN_Q_AU || !dec_ok {
            continue;
        }
        let peri = OrbitalElements {
            mean_anomaly: 0.0,
            ..elem
        };
        let p = pole_vector(elem.i, elem.omega_big);
        survivors.push(Oriented {
            pole: Vector3::new(p[0], p[1], p[2]),
            perihelion: peri.to_state_vector(GM_SUN).pos,
        });
    }
    Population {
        survivors,
        drawn,
        within_distance,
    }
}

/// Fractions of random survivor pairs meeting the cuts.
#[derive(Debug, Clone, Copy)]
pub struct PairFractions {
    /// Perihelion directions within [`PERIHELION_CUT_DEG`].
    pub perihelion: f64,
    /// Poles within [`POLE_CUT_DEG`].
    pub pole: f64,
    /// Both at once.
    pub joint: f64,
}

/// Sample `n_pairs` random distinct pairs of survivors and count the cuts.
pub fn pair_fractions<R: Rng>(pop: &[Oriented], n_pairs: u64, rng: &mut R) -> PairFractions {
    let (mut nq, mut np, mut nj) = (0_u64, 0_u64, 0_u64);
    for _ in 0..n_pairs {
        let j = rng.gen_range(0..pop.len());
        let mut k = rng.gen_range(0..pop.len() - 1);
        if k >= j {
            k += 1;
        }
        let q_ok =
            angular_distance(&pop[j].perihelion, &pop[k].perihelion) * RAD2DEG < PERIHELION_CUT_DEG;
        let p_ok = angular_distance(&pop[j].pole, &pop[k].pole) * RAD2DEG < POLE_CUT_DEG;
        nq += q_ok as u64;
        np += p_ok as u64;
        nj += (q_ok && p_ok) as u64;
    }
    let n = n_pairs as f64;
    PairFractions {
        perihelion: nq as f64 / n,
        pole: np as f64 / n,
        joint: nj as f64 / n,
    }
}

/// Seed of the single-realization runs (tests, film export).
pub const SEED: u64 = 1709_06813;

/// One realization of the Sect. 2.2 Monte Carlo: a population of
/// `n_survivors` selected at `epoch`, and `n_pairs` random pairs from it.
pub fn monte_carlo(
    n_survivors: usize,
    n_pairs: u64,
    epoch: Epoch,
    seed: u64,
) -> (Population, PairFractions) {
    let mut rng = StdRng::seed_from_u64(seed);
    let pop = synthetic_population(n_survivors, epoch, &mut rng);
    let fractions = pair_fractions(&pop.survivors, n_pairs, &mut rng);
    (pop, fractions)
}

/// Mean and sample standard deviation of independent realizations.
pub fn mean_and_scatter(x: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let mean = x.iter().sum::<f64>() / n;
    let var = x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0);
    (mean, var.sqrt())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn draw<R: Rng>(rng: &mut R) -> OrbitalElements {
        OrbitalElements {
            a: rng.gen_range(A_RANGE_AU.0..A_RANGE_AU.1),
            e: rng.gen_range(E_RANGE.0..E_RANGE.1),
            i: rng.gen_range(I_RANGE_DEG.0..I_RANGE_DEG.1) * DEG2RAD,
            omega_big: rng.gen_range(0.0..std::f64::consts::TAU),
            omega: rng.gen_range(0.0..std::f64::consts::TAU),
            mean_anomaly: 0.0,
        }
    }

    /// The search agrees with a brute-force scan of both orbits (the whole
    /// test orbit in eccentric anomaly, every Earth longitude) to the scan's
    /// own resolution, and never lies above it.
    #[test]
    fn perigee_matches_brute_force_scan() {
        let mut rng = StdRng::seed_from_u64(1406_0715);
        let earth: Vec<Vector3<f64>> = (0..2880)
            .map(|k| earth_position(k as f64 * std::f64::consts::TAU / 2880.0))
            .collect();
        for _ in 0..12 {
            let elem = draw(&mut rng);
            let s = elem.to_state_vector(GM_SUN);
            let (x_hat, y_hat) = (s.pos.normalize(), s.vel.normalize());
            let b = elem.a * (1.0 - elem.e * elem.e).sqrt();
            let mut brute = f64::INFINITY;
            for k in 0..20_000 {
                let ecc = k as f64 * std::f64::consts::TAU / 20_000.0;
                let pos = x_hat * (elem.a * (ecc.cos() - elem.e)) + y_hat * (b * ecc.sin());
                for e in &earth {
                    brute = brute.min((pos - e).norm());
                }
            }
            let found = perigee(&elem);
            assert!(
                found.distance_au <= brute + 1e-9,
                "{} > {brute}",
                found.distance_au
            );
            assert!(
                brute - found.distance_au < 2e-3,
                "{} vs {brute}",
                found.distance_au
            );
            assert!((found.geocentric.norm() - found.distance_au).abs() < 1e-12);
        }
    }

    /// Perigee is within Earth's aphelion distance of q, and is not always at
    /// perihelion ("sometimes but not always near perihelion").
    #[test]
    fn perigee_is_near_but_not_at_perihelion() {
        let mut rng = StdRng::seed_from_u64(1406_0715);
        let earth_aphelion = EARTH_A_AU * (1.0 + EARTH_E);
        let mut largest_offset_deg = 0.0_f64;
        for _ in 0..2000 {
            let elem = draw(&mut rng);
            let q = elem.a * (1.0 - elem.e);
            let found = perigee(&elem);
            assert!((found.distance_au - q).abs() <= earth_aphelion + 1e-9);
            largest_offset_deg = largest_offset_deg.max(found.true_anomaly.abs() * RAD2DEG);
        }
        assert!(largest_offset_deg > 1.0, "{largest_offset_deg}");
    }
}
