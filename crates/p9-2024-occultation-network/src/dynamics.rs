//! Orbits and their variational derivatives (Section 4.3).
//!
//! The paper integrates the Sun, the planets and its test bodies with
//! REBOUND and takes variational derivatives of every position with respect
//! to every model parameter. Here a body moves in the field of the Sun and
//! of the four giant planets, which follow fixed Kepler orbits, and the
//! linear variational equation
//!
//! d²δ/dt² = G(r, t) δ + f(r, v)
//!
//! is integrated along it (RK4, two-day steps) for each parameter, with
//! G the tidal tensor of the Sun and the giant planets:
//!
//! * the six components of the initial state (f = 0, unit initial δ);
//! * a Yarkovsky acceleration along the track, a fraction of the Sun's pull
//!   (Eq. 11);
//! * the Sun's GM;
//! * the masses of the two Kuiper-belt rings at 39.5 and 43 AU (their
//!   interior field to fourth order in r / R);
//! * the masses of five Planet X's 400 AU away in the canonical directions
//!   of Gomes et al. (2023), Table 1, which span every tidal field.

use nalgebra::{Matrix3, Vector3};
use p9_core::constants::{EARTH_MASS_SOLAR, GM_SUN};
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::types::{cartesian_to_elements, elements_to_cartesian, OrbitalElements, StateVector};

/// Integration step (days). Positions and derivatives are stored every
/// second step.
pub const STEP_DAYS: f64 = 2.0;
/// Spacing of the stored grid (days).
pub const GRID_DAYS: f64 = 2.0 * STEP_DAYS;

/// Column layout of the derivatives.
pub const N_STATE: usize = 6;
pub const COL_YARKOVSKY: usize = 6;
pub const COL_GM_SUN: usize = 7;
pub const COL_RINGS: usize = 8;
pub const N_RINGS: usize = 2;
pub const COL_TIDES: usize = 10;
pub const N_TIDES: usize = 5;
pub const N_COLS: usize = 15;

/// Distance of the canonical Planet X's (AU).
pub const TIDE_DISTANCE_AU: f64 = 400.0;
/// Gomes et al. (2023), Section 3.2: radii of the two Kuiper-belt rings
/// (AU) and the prior on each mass, 50% of 1e-2 Earth masses.
pub const KUIPER_RING_RADII_AU: [f64; N_RINGS] = [39.5, 43.0];
pub const KUIPER_RING_PRIOR_EARTH: f64 = 0.5e-2;

/// Gomes et al. (2023), Table 1: unit vectors (ecliptic) toward the five
/// canonical Planet X's.
pub fn canonical_directions() -> [Vector3<f64>; N_TIDES] {
    let s = 1.0 / 3.0_f64.sqrt();
    [
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
        Vector3::new(s, s, -s),
        Vector3::new(s, -s, s),
        Vector3::new(-s, s, s),
    ]
}

/// Tidal acceleration of one Earth mass at [`TIDE_DISTANCE_AU`] toward `n`
/// on a body at `r` (AU/day²).
pub fn tide_acceleration(r: &Vector3<f64>, n: &Vector3<f64>) -> Vector3<f64> {
    let k = EARTH_MASS_SOLAR * GM_SUN / TIDE_DISTANCE_AU.powi(3);
    k * (3.0 * r.dot(n) * n - r)
}

/// Field of a ring of one Earth mass and radius `radius_au` in the
/// ecliptic, at a point `r` well inside it (AU/day²): the l = 2 and l = 4
/// terms of the interior expansion.
pub fn ring_acceleration(r: &Vector3<f64>, radius_au: f64) -> Vector3<f64> {
    let gm = EARTH_MASS_SOLAR * GM_SUN;
    let r2 = r.norm_squared();
    let z2 = r.z * r.z;
    let quadrupole = gm / (2.0 * radius_au.powi(3)) * Vector3::new(r.x, r.y, -2.0 * r.z);
    let planar = (12.0 * r2 - 60.0 * z2) / 8.0;
    let hexadecapole = 3.0 * gm / (8.0 * radius_au.powi(5))
        * Vector3::new(
            r.x * planar,
            r.y * planar,
            r.z * (80.0 * z2 - 48.0 * r2) / 8.0,
        );
    quadrupole + hexadecapole
}

/// The giant planets on fixed Kepler orbits, tabulated every half step.
pub struct Rails {
    /// Days from J2000 of the first table entry.
    pub t0_days: f64,
    gm: Vec<f64>,
    /// Positions at t0 + k × STEP_DAYS / 2 (AU), one row per time.
    table: Vec<Vec<Vector3<f64>>>,
    elements: Vec<OrbitalElements>,
}

impl Rails {
    /// Tabulate from `t0_days` after J2000 for `duration_days`.
    pub fn new(t0_days: f64, duration_days: f64) -> Self {
        let planets = giant_planets_j2000();
        let gm: Vec<f64> = planets.iter().map(|p| p.gm).collect();
        let elements: Vec<OrbitalElements> = planets
            .iter()
            .map(|p| cartesian_to_elements(&p.state, GM_SUN + p.gm))
            .collect();
        let half = STEP_DAYS / 2.0;
        let n = (duration_days / half).ceil() as usize + 4 * (GRID_DAYS / half) as usize;
        let mut rails = Self {
            t0_days,
            gm,
            table: Vec::with_capacity(n),
            elements,
        };
        for k in 0..n {
            let t = t0_days + k as f64 * half;
            rails
                .table
                .push((0..4).map(|p| rails.planet_state(p, t).pos).collect());
        }
        rails
    }

    /// The Sun alone: Kepler motion, for checks against closed forms.
    pub fn sun_only(t0_days: f64, duration_days: f64) -> Self {
        let half = STEP_DAYS / 2.0;
        let n = (duration_days / half).ceil() as usize + 4 * (GRID_DAYS / half) as usize;
        Self {
            t0_days,
            gm: Vec::new(),
            table: vec![Vec::new(); n],
            elements: Vec::new(),
        }
    }

    /// Heliocentric state of giant planet `index` (0 = Jupiter) at `t_days`
    /// after J2000.
    pub fn planet_state(&self, index: usize, t_days: f64) -> StateVector {
        let orbit = self.elements[index];
        let gm = GM_SUN + self.gm[index];
        elements_to_cartesian(
            &OrbitalElements {
                mean_anomaly: orbit.mean_anomaly + orbit.mean_motion(gm) * t_days,
                ..orbit
            },
            gm,
        )
    }

    /// Acceleration of a massless body at `r` and the tidal tensor there,
    /// for the table entry `half_index`.
    fn field(&self, r: &Vector3<f64>, half_index: usize) -> (Vector3<f64>, Matrix3<f64>) {
        let (mut a, mut g) = point_mass(r, GM_SUN);
        for (gm, rp) in self.gm.iter().zip(&self.table[half_index]) {
            let (direct, tensor) = point_mass(&(r - rp), *gm);
            let rp3 = rp.norm().powi(3);
            a += direct - rp * (*gm / rp3);
            g += tensor;
        }
        (a, g)
    }
}

/// Pull of a point mass at the origin on a body at `d`, and its gradient.
fn point_mass(d: &Vector3<f64>, gm: f64) -> (Vector3<f64>, Matrix3<f64>) {
    let d2 = d.norm_squared();
    let d1 = d2.sqrt();
    (
        -gm * d / (d2 * d1),
        (3.0 * d * d.transpose() - d2 * Matrix3::identity()) * (gm / (d2 * d2 * d1)),
    )
}

#[derive(Clone)]
struct Variation {
    r: Vector3<f64>,
    v: Vector3<f64>,
    dr: [Vector3<f64>; N_COLS],
    dv: [Vector3<f64>; N_COLS],
}

impl Variation {
    fn derivative(&self, rails: &Rails, half_index: usize) -> Variation {
        let (a, g) = rails.field(&self.r, half_index);
        let r1 = self.r.norm();
        let sun = -GM_SUN * self.r / r1.powi(3);
        let along = self.r.cross(&self.v).cross(&self.r).normalize();
        let directions = canonical_directions();
        let mut dv = [Vector3::zeros(); N_COLS];
        for (c, slot) in dv.iter_mut().enumerate() {
            let force = match c {
                COL_YARKOVSKY => GM_SUN / (r1 * r1) * along,
                COL_GM_SUN => sun,
                c if (COL_RINGS..COL_RINGS + N_RINGS).contains(&c) => {
                    ring_acceleration(&self.r, KUIPER_RING_RADII_AU[c - COL_RINGS])
                }
                c if c >= COL_TIDES => tide_acceleration(&self.r, &directions[c - COL_TIDES]),
                _ => Vector3::zeros(),
            };
            *slot = g * self.dr[c] + force;
        }
        Variation {
            r: self.v,
            v: a,
            dr: self.dv,
            dv,
        }
    }

    fn shifted(&self, d: &Variation, h: f64) -> Variation {
        let mut out = self.clone();
        out.r += h * d.r;
        out.v += h * d.v;
        for c in 0..N_COLS {
            out.dr[c] += h * d.dr[c];
            out.dv[c] += h * d.dv[c];
        }
        out
    }
}

/// A reference orbit with its derivatives on the [`GRID_DAYS`] grid.
pub struct Trajectory {
    /// Days from J2000 of the first grid point.
    pub t0_days: f64,
    pub pos: Vec<Vector3<f64>>,
    pub vel: Vec<Vector3<f64>>,
    /// Derivative of the position with respect to each parameter (AU per
    /// unit parameter: AU, AU/day, fraction of solar gravity, fractional GM,
    /// Earth masses).
    pub partials: Vec<[Vector3<f64>; N_COLS]>,
}

impl Trajectory {
    /// Integrate from `initial` at the start of `rails` for `duration_days`.
    pub fn integrate(initial: &StateVector, rails: &Rails, duration_days: f64) -> Self {
        let mut s = Variation {
            r: initial.pos,
            v: initial.vel,
            dr: [Vector3::zeros(); N_COLS],
            dv: [Vector3::zeros(); N_COLS],
        };
        for c in 0..3 {
            s.dr[c][c] = 1.0;
            s.dv[c + 3][c] = 1.0;
        }
        let steps = 2 * (duration_days / GRID_DAYS).ceil() as usize;
        let h = STEP_DAYS;
        let mut out = Self {
            t0_days: rails.t0_days,
            pos: vec![s.r],
            vel: vec![s.v],
            partials: vec![s.dr],
        };
        for step in 0..steps {
            let k1 = s.derivative(rails, 2 * step);
            let k2 = s.shifted(&k1, 0.5 * h).derivative(rails, 2 * step + 1);
            let k3 = s.shifted(&k2, 0.5 * h).derivative(rails, 2 * step + 1);
            let k4 = s.shifted(&k3, h).derivative(rails, 2 * step + 2);
            let w = h / 6.0;
            s.r += w * (k1.r + 2.0 * k2.r + 2.0 * k3.r + k4.r);
            s.v += w * (k1.v + 2.0 * k2.v + 2.0 * k3.v + k4.v);
            for c in 0..N_COLS {
                s.dr[c] += w * (k1.dr[c] + 2.0 * k2.dr[c] + 2.0 * k3.dr[c] + k4.dr[c]);
                s.dv[c] += w * (k1.dv[c] + 2.0 * k2.dv[c] + 2.0 * k3.dv[c] + k4.dv[c]);
            }
            if step % 2 == 1 {
                out.pos.push(s.r);
                out.vel.push(s.v);
                out.partials.push(s.dr);
            }
        }
        out
    }

    fn bracket(&self, t_days: f64) -> (usize, f64) {
        let x = ((t_days - self.t0_days) / GRID_DAYS).clamp(0.0, (self.pos.len() - 1) as f64);
        let i = (x.floor() as usize).min(self.pos.len() - 2);
        (i, x - i as f64)
    }

    /// Position and velocity at `t_days` after J2000 (cubic Hermite).
    pub fn state(&self, t_days: f64) -> StateVector {
        let (i, u) = self.bracket(t_days);
        let (p0, p1) = (self.pos[i], self.pos[i + 1]);
        let (m0, m1) = (GRID_DAYS * self.vel[i], GRID_DAYS * self.vel[i + 1]);
        let (u2, u3) = (u * u, u * u * u);
        let pos = (2.0 * u3 - 3.0 * u2 + 1.0) * p0
            + (u3 - 2.0 * u2 + u) * m0
            + (-2.0 * u3 + 3.0 * u2) * p1
            + (u3 - u2) * m1;
        let vel = ((6.0 * u2 - 6.0 * u) * p0
            + (3.0 * u2 - 4.0 * u + 1.0) * m0
            + (-6.0 * u2 + 6.0 * u) * p1
            + (3.0 * u2 - 2.0 * u) * m1)
            / GRID_DAYS;
        StateVector::new(pos, vel)
    }

    /// Derivatives of the position at `t_days` (linear interpolation).
    pub fn partials_at(&self, t_days: f64) -> [Vector3<f64>; N_COLS] {
        let (i, u) = self.bracket(t_days);
        let mut out = [Vector3::zeros(); N_COLS];
        for (c, slot) in out.iter_mut().enumerate() {
            *slot = (1.0 - u) * self.partials[i][c] + u * self.partials[i + 1][c];
        }
        out
    }
}

/// Earth-Moon barycentre: JPL "Approximate Positions of the Planets" mean
/// elements at J2000 (<https://ssd.jpl.nasa.gov/planets/approx_pos.html>),
/// as a state `t_days` after J2000.
pub fn earth_state(t_days: f64) -> StateVector {
    let a: f64 = 1.000_002_61;
    let varpi = 102.937_681_93_f64.to_radians();
    let mean_longitude = 100.464_571_66_f64.to_radians();
    let n = (GM_SUN / a.powi(3)).sqrt();
    elements_to_cartesian(
        &OrbitalElements {
            a,
            e: 0.016_711_23,
            i: 0.0,
            omega_big: 0.0,
            omega: varpi,
            mean_anomaly: mean_longitude - varpi + n * t_days,
        },
        GM_SUN,
    )
}
