//! A reduced version of the paper's Fisher forecast (Sections 3-5).
//!
//! The paper integrates the eight planets, 343 asteroids, Kuiper-belt rings
//! and the solar J2 with REBOUND, differentiates every observation of its
//! Table 3 with respect to about 400 parameters, and marginalises down to
//! the five components of a tidal field. Here:
//!
//! * the bodies are the Earth-Moon barycentre, Mars, Jupiter and Saturn on
//!   heliocentric two-body orbits (JPL mean elements at J2000);
//! * the nuisance parameters are their 24 initial state components, with no
//!   priors, and optionally ([`Nuisance`]) the Sun's mass and the masses of
//!   the paper's two Kuiper-belt rings with its 50% priors. No planetary
//!   masses, asteroids, asteroid rings, J2, Uranus or Neptune, and no
//!   stochastic Kuiper-belt covariance (Section 3.3);
//! * the data are the spacecraft ranges of Table 3 to Mars, Jupiter and
//!   Saturn, taken as Earth-planet distances, each set spread evenly over
//!   its time span with the collective uncertainty the table lists. No
//!   astrometry.
//!
//! Fewer nuisance parameters can only lower `sigma_M`, and they do: see the
//! crate documentation for how far below Table 4 this lands.
//!
//! The derivatives come from the linear variational equation along each
//! orbit, `d''(delta)/dt^2 = G(r) delta + f`, integrated by RK4 for six
//! unit initial displacements and for the forcings of the Sun's mass, the
//! rings and the five tides `f_i = (G M_earth / d_X^3)(3 (r . n_i) n_i - r)`
//! of the canonical directions `n_i` of Table 1. The 5 x 5 tidal Fisher
//! matrix is the Schur complement of the nuisance block (eq. 17), and the
//! uncertainty for a Planet
//! X in any direction follows from eq. (A10), `1/sigma_M^2 = a^T F a`, with
//! `a` the decomposition of that direction's tidal tensor over the five
//! canonical ones.
//!
//! Ranges alone leave a rigid rotation of the whole system unconstrained.
//! Those three directions carry no information on the tide, and the state
//! block is inverted as a pseudo-inverse that drops them.

use nalgebra::{DMatrix, DVector, Matrix3, SMatrix, SVector, Vector3};
use p9_2009_iorio_saturn::saturn_mean_elements;
use p9_2014_iorio_vp113::mars_mean_elements;
use p9_core::constants::{AU_M, DEG2RAD, EARTH_MASS_SOLAR, GM_SUN, TWO_PI, YEAR_DAYS};
use p9_core::types::{elements_to_cartesian, OrbitalElements};

/// Reference distance of the canonical Planet X's, AU.
pub const D_X_AU: f64 = 400.0;

/// First and last year of the integration (the ranging data used span
/// 1976-2021).
const YEAR_START: f64 = 1976.0;
const YEAR_END: f64 = 2022.0;
/// Integration step, days.
const STEP_DAYS: f64 = 1.0;
/// Number of state parameters per body.
const N_STATE: usize = 6;
/// Number of tidal parameters.
const N_TIDE: usize = 5;

/// Table 1: unit vectors (ecliptic) toward the five canonical Planet X's.
pub fn canonical_directions() -> [Vector3<f64>; N_TIDE] {
    let s = 1.0 / 3.0_f64.sqrt();
    [
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(s, s, -s),
        Vector3::new(s, -s, s),
        Vector3::new(-s, s, s),
    ]
}

/// The tracked bodies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Body {
    Earth,
    Mars,
    Jupiter,
    Saturn,
}

const BODIES: [Body; 4] = [Body::Earth, Body::Mars, Body::Jupiter, Body::Saturn];

impl Body {
    fn index(self) -> usize {
        BODIES.iter().position(|b| *b == self).unwrap()
    }

    /// Mean elements at J2000 with the mean anomaly set from the mean
    /// longitude: JPL "Approximate Positions of the Planets", Table 1,
    /// <https://ssd.jpl.nasa.gov/planets/approx_pos.html>. Mars and Saturn
    /// come from the Iorio crates of this workspace; mean longitudes are
    /// 100.46457166 (EM Bary), -4.55343205 (Mars), 34.39644051 (Jupiter)
    /// and 49.95424423 deg (Saturn).
    pub fn elements_j2000(self) -> OrbitalElements {
        let with_longitude = |orbit: OrbitalElements, mean_longitude_deg: f64| OrbitalElements {
            mean_anomaly: (mean_longitude_deg * DEG2RAD - orbit.omega_big - orbit.omega)
                .rem_euclid(TWO_PI),
            ..orbit
        };
        let from_table = |a, e, i_deg: f64, varpi_deg: f64, node_deg: f64, l_deg| {
            with_longitude(
                OrbitalElements {
                    a,
                    e,
                    i: i_deg * DEG2RAD,
                    omega_big: node_deg * DEG2RAD,
                    omega: (varpi_deg - node_deg) * DEG2RAD,
                    mean_anomaly: 0.0,
                },
                l_deg,
            )
        };
        match self {
            Body::Earth => from_table(
                1.000_002_61,
                0.016_711_23,
                -0.000_015_31,
                102.937_681_93,
                0.0,
                100.464_571_66,
            ),
            Body::Mars => with_longitude(mars_mean_elements(), -4.553_432_05),
            Body::Jupiter => from_table(
                5.202_887_00,
                0.048_386_24,
                1.304_396_95,
                14.728_479_83,
                100.473_909_09,
                34.396_440_51,
            ),
            Body::Saturn => with_longitude(saturn_mean_elements(), 49.954_244_23),
        }
    }

    /// Heliocentric position `t_days` after J2000, AU.
    fn position(self, t_days: f64) -> Vector3<f64> {
        let orbit = self.elements_j2000();
        elements_to_cartesian(
            &OrbitalElements {
                mean_anomaly: orbit.mean_anomaly + orbit.mean_motion(GM_SUN) * t_days,
                ..orbit
            },
            GM_SUN,
        )
        .pos
    }
}

/// One ranging data set of Table 3.
#[derive(Debug, Clone, Copy)]
pub struct RangeSet {
    pub name: &'static str,
    pub target: Body,
    /// First and last calendar year of the "Time Span" column, inclusive.
    pub years: (f64, f64),
    /// The "Typical uncertainty / sqrt(N)" column: uncertainty of the whole
    /// set taken as one measurement, metres.
    pub sigma_m: f64,
}

/// Juno and Cassini ranging in the paper's nominal case, plus the earlier
/// Jupiter and Saturn flyby ranges tighter than 1 km (Table 3).
///
/// "Juno (presumed)" is listed for 2018-2025 at 3 m; the nominal case uses
/// it "only up to 2021". The paper adds points at the 2016-2017 spacing, so
/// half the span has half the points and `3 m x sqrt(2)`.
pub fn juno_cassini() -> Vec<RangeSet> {
    vec![
        RangeSet {
            name: "Ulysses",
            target: Body::Jupiter,
            years: (1992.0, 1992.0),
            sigma_m: 20.0,
        },
        RangeSet {
            name: "Juno",
            target: Body::Jupiter,
            years: (2016.0, 2017.0),
            sigma_m: 7.0,
        },
        RangeSet {
            name: "Juno (presumed, to 2021)",
            target: Body::Jupiter,
            years: (2018.0, 2021.0),
            sigma_m: 3.0 * std::f64::consts::SQRT_2,
        },
        RangeSet {
            name: "Voyager 1",
            target: Body::Saturn,
            years: (1980.0, 1980.0),
            sigma_m: 50.0,
        },
        RangeSet {
            name: "Voyager 2",
            target: Body::Saturn,
            years: (1981.0, 1981.0),
            sigma_m: 100.0,
        },
        RangeSet {
            name: "Cassini",
            target: Body::Saturn,
            years: (2004.0, 2017.0),
            sigma_m: 0.2,
        },
    ]
}

/// Mars ranging in the paper's nominal case (Table 3), sub-metre sets only.
/// The presumed 2014-2034 Odyssey and MRO sets are cut at 2021 and their
/// uncertainties scaled by `sqrt(21/8)`.
pub fn mars_ranging() -> Vec<RangeSet> {
    let cut = (21.0_f64 / 8.0).sqrt();
    vec![
        RangeSet {
            name: "Viking",
            target: Body::Mars,
            years: (1976.0, 1982.0),
            sigma_m: 0.5,
        },
        RangeSet {
            name: "MGS",
            target: Body::Mars,
            years: (1999.0, 2006.0),
            sigma_m: 0.002,
        },
        RangeSet {
            name: "Odyssey",
            target: Body::Mars,
            years: (2002.0, 2013.0),
            sigma_m: 0.008,
        },
        RangeSet {
            name: "MRO",
            target: Body::Mars,
            years: (2006.0, 2014.0),
            sigma_m: 0.02,
        },
        RangeSet {
            name: "Odyssey (presumed, to 2021)",
            target: Body::Mars,
            years: (2014.0, 2021.0),
            sigma_m: 0.006 * cut,
        },
        RangeSet {
            name: "MRO (presumed, to 2021)",
            target: Body::Mars,
            years: (2014.0, 2021.0),
            sigma_m: 0.009 * cut,
        },
    ]
}

/// Section 3.2: radii (AU) of the two ecliptic rings that stand for the
/// azimuthally symmetric Kuiper belt, each of nominal mass 1e-2 M_earth.
pub const KUIPER_RING_RADII_AU: [f64; 2] = [39.5, 43.0];
/// Section 3.2: Gaussian prior on each ring's mass, "a sigma of 50% of its
/// value", Earth masses.
pub const KUIPER_RING_PRIOR_EARTH: f64 = 0.5e-2;

/// Which nuisance parameters the tidal masses are marginalised over, on top
/// of the initial states of the tracked bodies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Nuisance {
    /// The Sun's mass, free and without prior (Section 3.2).
    pub solar_mass: bool,
    /// The masses of the two Kuiper-belt rings, with their 50% priors.
    pub kuiper_rings: bool,
}

impl Nuisance {
    /// Initial states only.
    pub const STATES_ONLY: Self = Self {
        solar_mass: false,
        kuiper_rings: false,
    };
    /// Initial states, the Sun's mass and the Kuiper-belt rings.
    pub const WITH_RINGS: Self = Self {
        solar_mass: true,
        kuiper_rings: true,
    };
}

/// Per-body column layout of the variational solution: six columns for the
/// body's own initial state, one for the Sun's fractional mass, two for the
/// ring masses, five for the canonical tides.
const COL_SUN: usize = N_STATE;
const COL_RING: usize = COL_SUN + 1;
const COL_TIDE: usize = COL_RING + KUIPER_RING_RADII_AU.len();
type Columns = SMatrix<f64, 3, 14>;

/// Position partials of one body on the integration grid: `d r(t) /
/// d(state at start)`, `d r(t) / d ln(M_sun)`, `d r(t) / d(ring mass)` and
/// `d r(t) / d(M_i)`, in AU per (AU, AU/day, 1, Earth mass, Earth mass at
/// 400 AU).
struct Partials {
    grid: Vec<Columns>,
}

/// Acceleration (AU/day^2) at interior point `r` from a uniform ring of one
/// Earth mass and radius `radius_au` in the ecliptic, to hexadecapole order:
/// the ring's potential inside is `-(G m / R) sum_l P_l(0) (r/R)^l P_l(cos
/// theta)` with `P_2(0) = -1/2`, `P_4(0) = 3/8`.
fn ring_acceleration(r: &Vector3<f64>, radius_au: f64) -> Vector3<f64> {
    let gm = GM_SUN * EARTH_MASS_SOLAR;
    let (x, y, z) = (r.x, r.y, r.z);
    let r2 = r.norm_squared();
    // grad of r^2 P_2 = (3 z^2 - r^2) / 2
    let grad2 = Vector3::new(-x, -y, 2.0 * z);
    // grad of r^4 P_4 = (35 z^4 - 30 z^2 r^2 + 3 r^4) / 8
    let in_plane = (12.0 * r2 - 60.0 * z * z) / 8.0;
    let grad4 = Vector3::new(
        in_plane * x,
        in_plane * y,
        (80.0 * z * z * z - 48.0 * z * r2) / 8.0,
    );
    gm * (-0.5 * grad2 / radius_au.powi(3) + 0.375 * grad4 / radius_au.powi(5))
}

fn year_to_days(year: f64) -> f64 {
    (year - 2000.0) * YEAR_DAYS
}

fn n_steps() -> usize {
    ((YEAR_END - YEAR_START) * YEAR_DAYS / STEP_DAYS).round() as usize
}

impl Partials {
    fn integrate(body: Body) -> Self {
        let t0 = year_to_days(YEAR_START);
        let tide_scale = GM_SUN * EARTH_MASS_SOLAR / D_X_AU.powi(3);
        let directions = canonical_directions();

        // Second derivative of the displacement columns at time t.
        let accel = |t: f64, d: &Columns| -> Columns {
            let r = body.position(t);
            let r_norm = r.norm();
            let r_hat = r / r_norm;
            let gradient: Matrix3<f64> =
                (3.0 * r_hat * r_hat.transpose() - Matrix3::identity()) * (GM_SUN / r_norm.powi(3));
            let mut out = gradient * d;
            {
                let mut col = out.column_mut(COL_SUN);
                col -= GM_SUN / r_norm.powi(3) * r;
            }
            for (i, radius) in KUIPER_RING_RADII_AU.iter().enumerate() {
                let mut col = out.column_mut(COL_RING + i);
                col += ring_acceleration(&r, *radius);
            }
            for (i, n) in directions.iter().enumerate() {
                let tide = tide_scale * (3.0 * r.dot(n) * n - r);
                let mut col = out.column_mut(COL_TIDE + i);
                col += tide;
            }
            out
        };

        let mut d = Columns::zeros();
        let mut v = Columns::zeros();
        for k in 0..3 {
            d[(k, k)] = 1.0;
            v[(k, 3 + k)] = 1.0;
        }
        let h = STEP_DAYS;
        let mut grid = Vec::with_capacity(n_steps() + 1);
        for step in 0..=n_steps() {
            grid.push(d);
            let t = t0 + step as f64 * h;
            let (k1d, k1v) = (v, accel(t, &d));
            let (k2d, k2v) = (v + 0.5 * h * k1v, accel(t + 0.5 * h, &(d + 0.5 * h * k1d)));
            let (k3d, k3v) = (v + 0.5 * h * k2v, accel(t + 0.5 * h, &(d + 0.5 * h * k2d)));
            let (k4d, k4v) = (v + h * k3v, accel(t + h, &(d + h * k3d)));
            d += h / 6.0 * (k1d + 2.0 * k2d + 2.0 * k3d + k4d);
            v += h / 6.0 * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);
        }
        Self { grid }
    }
}

/// The marginalised Fisher matrix of the five canonical tidal masses, in
/// (Earth masses at 400 AU)^-2.
#[derive(Debug, Clone)]
pub struct TidalFisher {
    pub matrix: SMatrix<f64, 5, 5>,
}

impl TidalFisher {
    /// Build the Fisher matrix for the given ranging sets, each multiplied
    /// in uncertainty by `sigma_scale`, and marginalise over the initial
    /// states of the Earth and of every target and over the `nuisance`
    /// parameters.
    pub fn from_ranging(sets: &[RangeSet], sigma_scale: f64, nuisance: Nuisance) -> Self {
        let n_rings = KUIPER_RING_RADII_AU.len();
        let sun0 = N_STATE * BODIES.len();
        let ring0 = sun0 + 1;
        let tide0 = ring0 + n_rings;
        let n_params = tide0 + N_TIDE;
        let earth = Partials::integrate(Body::Earth);
        let mut fisher = DMatrix::<f64>::zeros(n_params, n_params);
        let t0 = year_to_days(YEAR_START);
        if nuisance.kuiper_rings {
            for k in 0..n_rings {
                fisher[(ring0 + k, ring0 + k)] = KUIPER_RING_PRIOR_EARTH.powi(-2);
            }
        }

        for target in [Body::Mars, Body::Jupiter, Body::Saturn] {
            let own: Vec<&RangeSet> = sets.iter().filter(|s| s.target == target).collect();
            if own.is_empty() {
                continue;
            }
            let partials = Partials::integrate(target);
            for set in own {
                // Sample the span every 5 days; a single-year flyby is one
                // normal point at mid-year.
                let (first, last) = if set.years.0 == set.years.1 {
                    let mid = ((set.years.0 + 0.5 - YEAR_START) * YEAR_DAYS).round() as usize;
                    (mid, mid)
                } else {
                    (
                        ((set.years.0 - YEAR_START) * YEAR_DAYS).round() as usize,
                        ((set.years.1 + 1.0 - YEAR_START) * YEAR_DAYS).round() as usize,
                    )
                };
                let steps: Vec<usize> = (first..=last.min(n_steps())).step_by(5).collect();
                let weight = 1.0 / ((set.sigma_m * sigma_scale).powi(2) * steps.len() as f64);
                for step in steps {
                    let t = t0 + step as f64 * STEP_DAYS;
                    let los = (target.position(t) - Body::Earth.position(t)).normalize();
                    let g_target = (los.transpose() * partials.grid[step]) * AU_M;
                    let g_earth = (los.transpose() * earth.grid[step]) * AU_M;
                    let mut g = DVector::<f64>::zeros(n_params);
                    for k in 0..N_STATE {
                        g[Body::Earth.index() * N_STATE + k] = -g_earth[k];
                        g[target.index() * N_STATE + k] = g_target[k];
                    }
                    if nuisance.solar_mass {
                        g[sun0] = g_target[COL_SUN] - g_earth[COL_SUN];
                    }
                    if nuisance.kuiper_rings {
                        for k in 0..n_rings {
                            g[ring0 + k] = g_target[COL_RING + k] - g_earth[COL_RING + k];
                        }
                    }
                    for k in 0..N_TIDE {
                        g[tide0 + k] = g_target[COL_TIDE + k] - g_earth[COL_TIDE + k];
                    }
                    fisher.ger(weight, &g, &g, 1.0);
                }
            }
        }
        Self {
            matrix: marginalise(&fisher, tide0),
        }
    }

    /// Eq. (A10): 1-sigma uncertainty (Earth masses) on the mass of a Planet
    /// X at 400 AU toward the ecliptic unit vector `n`.
    pub fn sigma_m(&self, n: &Vector3<f64>) -> f64 {
        let a = tidal_decomposition(n);
        1.0 / (a.transpose() * self.matrix * a)[(0, 0)].sqrt()
    }

    /// `sigma_M` over `n_points` directions spread evenly over the sky
    /// (a Fibonacci lattice), with the direction of each.
    pub fn sky_map(&self, n_points: usize) -> Vec<(Vector3<f64>, f64)> {
        let golden = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
        (0..n_points)
            .map(|k| {
                let z = 1.0 - (2.0 * k as f64 + 1.0) / n_points as f64;
                let rho = (1.0 - z * z).sqrt();
                let phi = golden * k as f64;
                let n = Vector3::new(rho * phi.cos(), rho * phi.sin(), z);
                (n, self.sigma_m(&n))
            })
            .collect()
    }
}

/// Eq. (17): Schur complement of the first `n_nuisance` parameters. The
/// nuisance block is rescaled to unit diagonal and inverted as a
/// pseudo-inverse, so parameters the data do not touch and exactly
/// unconstrained combinations (a rigid rotation) drop out.
fn marginalise(fisher: &DMatrix<f64>, n_nuisance: usize) -> SMatrix<f64, 5, 5> {
    let scale: Vec<f64> = (0..n_nuisance)
        .map(|i| {
            let d = fisher[(i, i)];
            if d > 0.0 {
                1.0 / d.sqrt()
            } else {
                0.0
            }
        })
        .collect();
    let nn = DMatrix::from_fn(n_nuisance, n_nuisance, |i, j| {
        fisher[(i, j)] * scale[i] * scale[j]
    });
    let nt = DMatrix::from_fn(n_nuisance, N_TIDE, |i, j| {
        fisher[(i, n_nuisance + j)] * scale[i]
    });
    let pinv = nn
        .svd(true, true)
        .pseudo_inverse(1.0e-11)
        .expect("pseudo-inverse of the state block");
    let correction = nt.transpose() * pinv * &nt;
    SMatrix::<f64, 5, 5>::from_fn(|i, j| {
        fisher[(n_nuisance + i, n_nuisance + j)] - correction[(i, j)]
    })
}

/// Independent components (xx, yy, xy, xz, yz) of the traceless tidal
/// tensor `3 n n^T - 1` of a unit vector.
fn tidal_components(n: &Vector3<f64>) -> SVector<f64, 5> {
    SVector::<f64, 5>::new(
        3.0 * n.x * n.x - 1.0,
        3.0 * n.y * n.y - 1.0,
        3.0 * n.x * n.y,
        3.0 * n.x * n.z,
        3.0 * n.y * n.z,
    )
}

/// Eq. (A9): coefficients `a_i` such that the tidal field of a unit mass
/// toward `n` is the sum of `a_i` times the fields of the five canonical
/// masses.
pub fn tidal_decomposition(n: &Vector3<f64>) -> SVector<f64, 5> {
    let dirs = canonical_directions();
    let basis = SMatrix::<f64, 5, 5>::from_fn(|row, col| tidal_components(&dirs[col])[row]);
    basis
        .lu()
        .solve(&tidal_components(&n.normalize()))
        .expect("canonical directions span the tidal fields")
}

/// Summary of a sky map of `sigma_M`, as in the paper's Table 4.
#[derive(Debug, Clone, Copy)]
pub struct SkySummary {
    pub min: f64,
    pub median: f64,
    pub max: f64,
    /// Ecliptic latitude of the worst direction, degrees.
    pub max_latitude_deg: f64,
    /// Fraction of the sky with `sigma_M < 1`: 5 M_earth at 400 AU is a
    /// 5-sigma detection.
    pub f400: f64,
    /// Fraction of the sky with `sigma_M < 0.125`: the same at 800 AU.
    pub f800: f64,
    /// `sigma_M` below which 90% of the sky lies.
    pub p90: f64,
}

impl SkySummary {
    pub fn of(map: &[(Vector3<f64>, f64)]) -> Self {
        let mut sorted: Vec<&(Vector3<f64>, f64)> = map.iter().collect();
        sorted.sort_by(|a, b| a.1.total_cmp(&b.1));
        let n = sorted.len();
        let below = |x: f64| sorted.iter().filter(|p| p.1 < x).count() as f64 / n as f64;
        let worst = sorted[n - 1];
        Self {
            min: sorted[0].1,
            median: sorted[n / 2].1,
            max: worst.1,
            max_latitude_deg: worst.0.z.asin() / DEG2RAD,
            f400: below(1.0),
            f800: below(0.125),
            p90: sorted[(0.9 * n as f64) as usize].1,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    /// Any direction's tidal tensor is reproduced by the five canonical
    /// ones, and a canonical direction decomposes into itself.
    #[test]
    fn decomposition_reproduces_the_tidal_tensor() {
        let dirs = canonical_directions();
        let n = Vector3::new(0.3, -0.5, 0.8).normalize();
        let a = tidal_decomposition(&n);
        let mut sum = Matrix3::zeros();
        for (ai, d) in a.iter().zip(dirs.iter()) {
            sum += *ai * (3.0 * d * d.transpose() - Matrix3::identity());
        }
        let want = 3.0 * n * n.transpose() - Matrix3::identity();
        assert_relative_eq!(sum, want, epsilon = 1e-12);

        let a3 = tidal_decomposition(&dirs[2]);
        for k in 0..5 {
            assert_relative_eq!(a3[k], if k == 2 { 1.0 } else { 0.0 }, epsilon = 1e-12);
        }
    }

    /// The variational columns match finite differences of the Kepler
    /// orbit: a displaced initial state propagated on its own conic.
    #[test]
    fn state_partials_match_a_displaced_kepler_orbit() {
        use p9_core::types::{cartesian_to_elements, StateVector};
        let body = Body::Jupiter;
        let partials = Partials::integrate(body);
        let t0 = year_to_days(YEAR_START);
        let orbit = body.elements_j2000();
        let start = elements_to_cartesian(
            &OrbitalElements {
                mean_anomaly: orbit.mean_anomaly + orbit.mean_motion(GM_SUN) * t0,
                ..orbit
            },
            GM_SUN,
        );
        let step = 9000;
        let dt = step as f64 * STEP_DAYS;
        let propagate = |s: &StateVector| {
            let el = cartesian_to_elements(s, GM_SUN);
            elements_to_cartesian(
                &OrbitalElements {
                    mean_anomaly: el.mean_anomaly + el.mean_motion(GM_SUN) * dt,
                    ..el
                },
                GM_SUN,
            )
            .pos
        };
        let eps = 1.0e-6;
        let mut shifted = start;
        shifted.pos.x += eps;
        let fd = (propagate(&shifted) - propagate(&start)) / eps;
        let col = partials.grid[step].column(0);
        assert_relative_eq!(fd, col.into_owned(), epsilon = 2e-3 * fd.norm());
    }

    /// The tidal column agrees with a direct integration of Jupiter's orbit
    /// in the tide of a Planet X heavy enough (5e4 M_earth at 400 AU along
    /// x) for the displacement to dwarf the integration error, and for
    /// 5 M_earth it is tens of metres after one orbit, the scale of the
    /// paper's eq. (6) (20 uas, 75 m at 5.2 AU).
    #[test]
    fn tidal_column_matches_a_direct_integration() {
        let body = Body::Jupiter;
        let partials = Partials::integrate(body);
        let mass_earth = 5.0e4;
        let k = mass_earth * GM_SUN * EARTH_MASS_SOLAR / D_X_AU.powi(3);
        let n_x = canonical_directions()[0];
        let acc =
            |r: &Vector3<f64>| -GM_SUN * r / r.norm().powi(3) + k * (3.0 * r.dot(&n_x) * n_x - r);

        let t0 = year_to_days(YEAR_START);
        let orbit = body.elements_j2000();
        let start = elements_to_cartesian(
            &OrbitalElements {
                mean_anomaly: orbit.mean_anomaly + orbit.mean_motion(GM_SUN) * t0,
                ..orbit
            },
            GM_SUN,
        );
        let (mut r, mut v) = (start.pos, start.vel);
        let step = (12.0 * YEAR_DAYS / STEP_DAYS) as usize;
        let h = STEP_DAYS;
        for _ in 0..step {
            let (k1r, k1v) = (v, acc(&r));
            let (k2r, k2v) = (v + 0.5 * h * k1v, acc(&(r + 0.5 * h * k1r)));
            let (k3r, k3v) = (v + 0.5 * h * k2v, acc(&(r + 0.5 * h * k2r)));
            let (k4r, k4v) = (v + h * k3v, acc(&(r + h * k3r)));
            r += h / 6.0 * (k1r + 2.0 * k2r + 2.0 * k3r + k4r);
            v += h / 6.0 * (k1v + 2.0 * k2v + 2.0 * k3v + k4v);
        }
        let direct = r - body.position(t0 + step as f64 * h);
        let linear = mass_earth * partials.grid[step].column(COL_TIDE).into_owned();
        assert_relative_eq!(direct, linear, epsilon = 2e-3 * direct.norm());

        let shift_m = 5.0 * partials.grid[step].column(COL_TIDE).norm() * AU_M;
        assert!((20.0..200.0).contains(&shift_m), "{shift_m} m");
    }

    /// A ring pulls an interior body outward in the plane and toward the
    /// plane off it, with the quadrupole strength `G m r / (2 R^3)`.
    #[test]
    fn ring_acceleration_matches_its_quadrupole() {
        let radius = 40.0;
        let gm = GM_SUN * EARTH_MASS_SOLAR;
        let a = ring_acceleration(&Vector3::new(0.4, 0.0, 0.0), radius);
        assert_relative_eq!(a.x, gm * 0.4 / (2.0 * radius.powi(3)), max_relative = 1e-3);
        let b = ring_acceleration(&Vector3::new(0.0, 0.0, 0.4), radius);
        assert_relative_eq!(b.z, -gm * 0.4 / radius.powi(3), max_relative = 1e-3);
    }

    /// Scaling every uncertainty by s scales sigma_M by s.
    #[test]
    fn sigma_scales_with_the_ranging_uncertainty() {
        let sets = juno_cassini();
        let n = Vector3::new(1.0, 0.0, 0.0);
        let one = TidalFisher::from_ranging(&sets, 1.0, Nuisance::STATES_ONLY).sigma_m(&n);
        let three = TidalFisher::from_ranging(&sets, 3.0, Nuisance::STATES_ONLY).sigma_m(&n);
        assert_relative_eq!(three / one, 3.0, max_relative = 1e-6);
    }
}
