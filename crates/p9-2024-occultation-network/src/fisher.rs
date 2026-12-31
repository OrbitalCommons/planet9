//! Fisher matrices and the sky map of σ_M (Section 4.4, Section 5).
//!
//! Each occulter has seven parameters of its own (initial state and a
//! Yarkovsky acceleration) and shares fifteen with every other one: the
//! Earth's initial state, the Sun's GM, a global radiation-pressure
//! coefficient, the two Kuiper-belt ring masses and five tidal masses.
//! Following Gomes et al. (2023) Eq. (17), each body's own parameters are
//! marginalised as soon as its events are in ([`BodyFisher`]), so the
//! running matrix stays 15 × 15 ([`SharedFisher`]). At the end the ten
//! shared nuisance parameters are marginalised too, leaving the 5 × 5
//! matrix of the tidal masses ([`TidalFisher`]), from which the
//! uncertainty of a Planet X in any direction follows.

use crate::dynamics::{KUIPER_RING_PRIOR_EARTH, N_TIDES};
use nalgebra::{SMatrix, SVector, Vector3};
use p9_core::forces::tidal_basis::canonical_directions;

/// Parameters private to one occulter.
pub const N_LOCAL: usize = 7;
/// Parameters shared by all occulters, and where each sits.
pub const N_SHARED: usize = 15;
pub const SH_EARTH: usize = 0;
pub const SH_GM_SUN: usize = 6;
pub const SH_RADIATION: usize = 7;
pub const SH_RINGS: usize = 8;
pub const SH_TIDES: usize = 10;
/// Length of one observation's derivative row: local then shared.
pub const N_ROW: usize = N_LOCAL + N_SHARED;

/// Prior on the Sun's GM as a fraction of itself. Planetary ranging fixes
/// it to better than this; without it the overall scale of the solar
/// system is free, because occultations measure directions.
pub const GM_SUN_PRIOR: f64 = 1.0e-10;
/// Section 5: σ_M at 400 AU that makes 5 Earth masses at 800 AU a 5σ
/// detection.
pub const SIGMA_DETECTION: f64 = 0.125;

pub type SharedMatrix = SMatrix<f64, N_SHARED, N_SHARED>;
pub type TidalMatrix = SMatrix<f64, N_TIDES, N_TIDES>;

/// Fisher matrix of one body's observations over its own and the shared
/// parameters.
#[derive(Default)]
pub struct BodyFisher {
    /// One row per observation, already divided by its uncertainty.
    rows: Vec<[f64; N_ROW]>,
}

impl BodyFisher {
    /// Add one observation with derivative `row` and uncertainty `sigma`.
    pub fn add(&mut self, row: &[f64; N_ROW], sigma: f64) {
        let mut weighted = *row;
        weighted.iter_mut().for_each(|x| *x /= sigma);
        self.rows.push(weighted);
    }

    /// Marginalise the body's own parameters. In matrix form this is
    /// F_ss − F_sl F_ll⁻¹ F_ls; it is done here on the observations, by
    /// projecting the shared columns onto the complement of the local ones
    /// (Gram-Schmidt, twice), which cannot lose positivity to round-off.
    /// A local direction the data do not constrain is dropped.
    pub fn marginalised(mut self) -> SharedMatrix {
        let rows = &mut self.rows;
        let dot = |rows: &[[f64; N_ROW]], a: usize, b: usize| -> f64 {
            rows.iter().map(|r| r[a] * r[b]).sum()
        };
        for k in 0..N_LOCAL {
            let before = dot(rows, k, k).sqrt();
            for _pass in 0..2 {
                for j in 0..k {
                    let overlap = dot(rows, j, k);
                    rows.iter_mut().for_each(|r| r[k] -= overlap * r[j]);
                }
            }
            let norm = dot(rows, k, k).sqrt();
            let keep = norm > 1.0e-9 * before && norm > 0.0;
            rows.iter_mut()
                .for_each(|r| r[k] = if keep { r[k] / norm } else { 0.0 });
        }
        for _pass in 0..2 {
            for k in 0..N_LOCAL {
                for j in N_LOCAL..N_ROW {
                    let overlap = dot(rows, k, j);
                    rows.iter_mut().for_each(|r| r[j] -= overlap * r[k]);
                }
            }
        }
        let mut out = SharedMatrix::zeros();
        for r in rows.iter() {
            for i in 0..N_SHARED {
                for j in i..N_SHARED {
                    out[(i, j)] += r[N_LOCAL + i] * r[N_LOCAL + j];
                }
            }
        }
        for i in 0..N_SHARED {
            for j in 0..i {
                out[(i, j)] = out[(j, i)];
            }
        }
        out
    }
}

/// Which shared nuisance parameters are free.
#[derive(Debug, Clone, Copy)]
pub struct Nuisance {
    /// The Earth's initial state, with no prior.
    pub earth_state: bool,
    /// The global radiation-pressure coefficient, with no prior.
    pub radiation: bool,
    /// The two Kuiper-belt ring masses, with the 50% prior of Gomes et al.
    /// (2023).
    pub kuiper_rings: bool,
}

impl Nuisance {
    /// Everything free: the model described in Section 4.3, as far as it
    /// is implemented here.
    pub const ALL: Self = Self {
        earth_state: true,
        radiation: true,
        kuiper_rings: true,
    };
    /// The ring masses taken as known.
    pub const RINGS_KNOWN: Self = Self {
        kuiper_rings: false,
        ..Self::ALL
    };
}

/// The accumulated matrix over the shared parameters.
#[derive(Debug, Clone, Copy)]
pub struct SharedFisher(pub SharedMatrix);

impl SharedFisher {
    /// Marginalise the shared nuisance parameters, leaving the five tidal
    /// masses (Earth masses at 400 AU).
    pub fn tidal(&self, nuisance: Nuisance) -> TidalFisher {
        const N_NUISANCE: usize = SH_TIDES;
        let mut m = self.0;
        m[(SH_GM_SUN, SH_GM_SUN)] += GM_SUN_PRIOR.powi(-2);
        // A parameter held fixed gets an overwhelming prior, in units of
        // its own information so that the scaling below stays sane.
        let hold = |m: &mut SharedMatrix, i: usize| m[(i, i)] = m[(i, i)].max(1.0) * 1.0e12;
        for r in SH_RINGS..SH_TIDES {
            if nuisance.kuiper_rings {
                m[(r, r)] += KUIPER_RING_PRIOR_EARTH.powi(-2);
            } else {
                hold(&mut m, r);
            }
        }
        if !nuisance.earth_state {
            (SH_EARTH..SH_GM_SUN).for_each(|i| hold(&mut m, i));
        }
        if !nuisance.radiation {
            hold(&mut m, SH_RADIATION);
        }
        let scale: SVector<f64, N_NUISANCE> =
            SVector::from_fn(|i, _| m[(i, i)].max(f64::MIN_POSITIVE).sqrt().recip());
        let block =
            SMatrix::<f64, N_NUISANCE, N_NUISANCE>::from_fn(|i, j| scale[i] * m[(i, j)] * scale[j]);
        let cross =
            SMatrix::<f64, N_NUISANCE, N_TIDES>::from_fn(|i, j| scale[i] * m[(i, N_NUISANCE + j)]);
        let eigen = block.symmetric_eigen();
        let largest = eigen.eigenvalues.max();
        let projected = eigen.eigenvectors.transpose() * cross;
        let mut out = TidalMatrix::from_fn(|i, j| m[(N_NUISANCE + i, N_NUISANCE + j)]);
        for k in 0..N_NUISANCE {
            let lambda = eigen.eigenvalues[k];
            if lambda > 1.0e-13 * largest {
                let row = projected.row(k);
                out -= row.transpose() * row / lambda;
            }
        }
        TidalFisher { matrix: out }
    }
}

impl std::ops::Add for SharedFisher {
    type Output = SharedFisher;
    fn add(self, other: SharedFisher) -> SharedFisher {
        SharedFisher(self.0 + other.0)
    }
}

/// Components of the tidal tensor 3 n nᵀ − 1 of a unit mass toward `n` on
/// an orthonormal basis of traceless symmetric tensors: m = 0, the two
/// m = 1 and the two m = 2 terms about the ecliptic pole. Its squared
/// length is 6 for every direction.
pub fn tidal_components(n: &Vector3<f64>) -> SVector<f64, N_TIDES> {
    let n = n.normalize();
    let r2 = 2.0_f64.sqrt();
    SVector::<f64, N_TIDES>::new(
        3.0 * (3.0 * n.z * n.z - 1.0) / 6.0_f64.sqrt(),
        3.0 * r2 * n.x * n.z,
        3.0 * r2 * n.y * n.z,
        3.0 * (n.x * n.x - n.y * n.y) / r2,
        3.0 * r2 * n.x * n.y,
    )
}

/// The "KBO floor" of Gomes et al. (2023): the tidal field of the Kuiper
/// belt's lumps and of its large bodies of uncertain mass, which no data
/// inside Neptune's orbit can tell from a Planet X.
///
/// The paper adds a 5 × 5 covariance that neither it nor Gomes et al.
/// print. Their Table 4 gives its sky map as min / median / max =
/// 0.053 / 0.066 / 0.071 Earth masses, and their Section 5.4 says the pole
/// is the best-constrained direction. An axisymmetric covariance has
/// three variances (m = 0, 1, 2), and those three numbers fix them: the
/// pole gives m = 0, the ecliptic then gives m = 2, and the median, which
/// falls at latitude 30°, gives m = 1.
#[derive(Debug, Clone, Copy)]
pub struct KboFloor {
    /// σ_M (Earth masses at 400 AU) of a pure m = 0, 1, 2 field.
    pub sigma: [f64; 3],
}

impl KboFloor {
    /// From the sky minimum (pole), median (latitude 30°) and maximum
    /// (ecliptic) of the floor's σ_M map.
    pub fn from_sky_summary(min: f64, median: f64, max: f64) -> Self {
        let s0 = min;
        // Ecliptic: weights 1/4 (m = 0) and 3/4 (m = 2).
        let s2 = (0.75 / (max.powi(-2) - 0.25 * s0.powi(-2))).sqrt();
        // Latitude 30°: weights 1/64, 9/16 and 27/64.
        let s1 = (0.5625 / (median.powi(-2) - s0.powi(-2) / 64.0 - 0.421_875 * s2.powi(-2))).sqrt();
        Self {
            sigma: [s0, s1, s2],
        }
    }

    /// Gomes et al. (2023), Table 4, row "KBO floor".
    pub fn published() -> Self {
        Self::from_sky_summary(0.053, 0.066, 0.071)
    }

    /// Covariance of the tidal components.
    fn covariance(&self) -> TidalMatrix {
        let [s0, s1, s2] = self.sigma;
        TidalMatrix::from_diagonal(&SVector::<f64, N_TIDES>::new(
            6.0 * s0 * s0,
            6.0 * s1 * s1,
            6.0 * s1 * s1,
            6.0 * s2 * s2,
            6.0 * s2 * s2,
        ))
    }
}

/// Fisher matrix of the five canonical tidal masses.
#[derive(Debug, Clone, Copy)]
pub struct TidalFisher {
    pub matrix: TidalMatrix,
}

impl TidalFisher {
    /// No data at all.
    pub fn empty() -> Self {
        Self {
            matrix: TidalMatrix::zeros(),
        }
    }

    /// Covariance of the tidal components, with the floor added if given.
    fn covariance(&self, floor: Option<&KboFloor>) -> Option<TidalMatrix> {
        let directions = canonical_directions();
        let basis = TidalMatrix::from_fn(|row, col| tidal_components(&directions[col])[row]);
        let floor = floor.map_or_else(TidalMatrix::zeros, KboFloor::covariance);
        if self.matrix == TidalMatrix::zeros() {
            return Some(floor);
        }
        let data = basis * self.matrix.try_inverse()? * basis.transpose();
        Some(data + floor)
    }

    /// Sky map of σ_M on `n_points` directions of equal area (a Fibonacci
    /// lattice), with the floor added in covariance if given.
    pub fn sky_map(&self, n_points: usize, floor: Option<&KboFloor>) -> Vec<(Vector3<f64>, f64)> {
        let precision = self
            .covariance(floor)
            .and_then(|c| c.try_inverse())
            .expect("tidal covariance is positive definite");
        let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
        (0..n_points)
            .map(|k| {
                let z = 1.0 - (2.0 * k as f64 + 1.0) / n_points as f64;
                let rho = (1.0 - z * z).sqrt();
                let phi = golden * k as f64;
                let n = Vector3::new(rho * phi.cos(), rho * phi.sin(), z);
                let q = tidal_components(&n);
                (n, (q.transpose() * precision * q)[(0, 0)].powf(-0.5))
            })
            .collect()
    }
}

/// Summary of a σ_M sky map.
#[derive(Debug, Clone, Copy)]
pub struct SkySummary {
    pub min: f64,
    pub median: f64,
    /// σ_M achieved or bettered over 90% of the sky (Figs. 6 and 8).
    pub p90: f64,
    pub max: f64,
    /// Fraction of the sky with σ_M < 0.125: a 5σ detection of 5 Earth
    /// masses at 800 AU.
    pub fraction_detected: f64,
    /// Ecliptic latitude of the worst direction (degrees).
    pub worst_latitude_deg: f64,
}

impl SkySummary {
    pub fn of(map: &[(Vector3<f64>, f64)]) -> Self {
        let mut sorted: Vec<&(Vector3<f64>, f64)> = map.iter().collect();
        sorted.sort_by(|a, b| a.1.total_cmp(&b.1));
        let n = sorted.len();
        let detected = sorted.iter().filter(|p| p.1 < SIGMA_DETECTION).count();
        Self {
            min: sorted[0].1,
            median: sorted[n / 2].1,
            p90: sorted[(0.9 * n as f64) as usize].1,
            max: sorted[n - 1].1,
            fraction_detected: detected as f64 / n as f64,
            worst_latitude_deg: sorted[n - 1].0.z.asin().to_degrees(),
        }
    }
}
