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
//!    Ω, ω ∈ (0, 360)°; kept if currently closer than 90 AU, q > 30 AU and
//!    |δ| < 24°. Unspecified in the paper and chosen here: the mean anomaly
//!    is uniform (time-weighted position), and the 90 AU "perigee" cut and
//!    the declination use the heliocentric position (Earth's 1 AU offset
//!    shifts δ by at most 0.6° at 90 AU).

use nalgebra::Vector3;
use p9_core::analysis::poles::pole_vector;
use p9_core::constants::{DEG2RAD, GM_SUN, RAD2DEG};
use p9_core::coords::sky::{angular_distance, ecliptic_vec_declination};
use p9_core::types::OrbitalElements;
use rand::Rng;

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
    /// Orbits currently within [`MAX_DISTANCE_AU`] (before the q and δ cuts).
    pub within_distance: u64,
}

impl Population {
    /// Fraction of the distance-selected orbits that also pass q > 30 AU and
    /// |δ| < 24°.
    pub fn q_dec_pass_fraction(&self) -> f64 {
        self.survivors.len() as f64 / self.within_distance as f64
    }
}

/// Where the 90 AU and |δ| < 24° cuts are applied.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Epoch {
    /// At a uniformly drawn mean anomaly (object seen wherever it is now).
    Random,
    /// At perihelion (object discovered at perihelion, the setting of the
    /// authors' 2014 declination-bias model; "perigee < 90 AU" then reads as
    /// q < 90 AU).
    Perihelion,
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
                Epoch::Perihelion => 0.0,
            },
        };
        let pos = elem.to_state_vector(GM_SUN).pos;
        if pos.norm() >= MAX_DISTANCE_AU {
            continue;
        }
        within_distance += 1;
        if elem.a * (1.0 - elem.e) <= MIN_Q_AU
            || ecliptic_vec_declination(&pos).abs() * RAD2DEG >= MAX_ABS_DEC_DEG
        {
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
