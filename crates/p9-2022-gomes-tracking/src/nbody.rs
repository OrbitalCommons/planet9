//! Newtonian N-body integration of the Sun and the eight planets with the
//! variational columns of Section 4.1.
//!
//! The paper integrates with REBOUND (IAS15) and its variational-equations
//! module. Here the nine massive bodies are integrated with a fixed-step
//! fourth-order Runge-Kutta scheme, and alongside them the linearised
//! equations
//!
//! `delta_i'' = sum_j G m_j T_ij (delta_j - delta_i) + f_i`
//!
//! for one column per model parameter ([`Layout`]). The columns of the
//! planets' initial states start from a unit displacement and have no
//! forcing; every other column starts from zero and is driven by the
//! acceleration `f_i` that a unit of its parameter adds to body `i`:
//!
//! * a planet's or the Sun's mass: the attraction of that body;
//! * the solar J2 (eq. 19), in units of 1e-7;
//! * the mass of the Pluto system and of each asteroid, which move as test
//!   particles in the field of the nine massive bodies (the paper fixes their
//!   initial states too);
//! * the masses of the two main-belt and two Kuiper-belt rings (eq. 18,
//!   evaluated by quadrature around the ring);
//! * the five canonical Planet X's of Table 1, as tides about the barycentre.
//!
//! Second-order terms (an asteroid's mass changing a planet's orbit which
//! changes its pull on another) are in the variational equations; the
//! response of the test particles' own paths to the parameters is not, which
//! is second order in the asteroid masses.

use crate::bodies::SolarSystem;
use nalgebra::Vector3;
use p9_core::constants::{EARTH_MASS_SOLAR, GM_SUN, RADIUS_SUN_AU};

/// The Sun and the eight planets (planet-system barycentres).
pub const N_MASSIVE: usize = 9;
pub const N_PLANETS: usize = 8;
/// Index of the Sun and of the Earth-Moon barycentre among the massive
/// bodies; planet `p` (1 = Mercury ... 8 = Neptune) has index `p`.
pub const SUN: usize = 0;
pub const EARTH: usize = 3;

/// Reference distance of the canonical Planet X's, AU.
pub const D_X_AU: f64 = 400.0;
/// Number of tidal parameters.
pub const N_TIDE: usize = 5;

/// Section 3.2: radii (AU) of the two ecliptic rings that stand for the
/// small main-belt asteroids.
pub const MAIN_BELT_RING_RADII_AU: [f64; 2] = [2.06, 3.27];
/// Section 3.2: radii (AU) of the two ecliptic rings that stand for the
/// azimuthally symmetric Kuiper belt.
pub const KUIPER_RING_RADII_AU: [f64; 2] = [39.5, 43.0];
/// Section 4.1: the Sun's north pole "is tilted from the north ecliptic pole
/// by 16.12 deg in right ascension and -2.70 deg in declination".
pub const SOLAR_POLE_OFFSET_DEG: (f64, f64) = (16.12, -2.70);
/// Obliquity of the ecliptic at J2000 (IAU 1976, the value Horizons quotes
/// for its ecliptic frame: 84381.448 arcsec), degrees.
pub const OBLIQUITY_DEG: f64 = 84_381.448 / 3600.0;
/// Unit of the J2 column.
pub const J2_UNIT: f64 = 1.0e-7;
/// Section 4.1: J2 is differenced "about an initial value taken of 2.2e-7".
pub const J2_NOMINAL: f64 = 2.2e-7;
/// Section 3.2: nominal mass of each Kuiper-belt ring, Earth masses.
pub const KUIPER_RING_MASS_EARTH: f64 = 1.0e-2;

/// Points of the quadrature around a ring.
const RING_POINTS: usize = 96;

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

/// The equatorial north pole in ecliptic coordinates.
pub fn celestial_pole() -> Vector3<f64> {
    let eps = OBLIQUITY_DEG.to_radians();
    Vector3::new(0.0, eps.sin(), eps.cos())
}

/// The Sun's rotation pole in ecliptic coordinates, from the paper's offsets
/// from the ecliptic pole (right ascension 270 deg, declination 90 deg minus
/// the obliquity).
pub fn solar_pole() -> Vector3<f64> {
    let eps = OBLIQUITY_DEG.to_radians();
    let ra = (270.0 + SOLAR_POLE_OFFSET_DEG.0).to_radians();
    let dec = (90.0 - OBLIQUITY_DEG + SOLAR_POLE_OFFSET_DEG.1).to_radians();
    let eq = Vector3::new(dec.cos() * ra.cos(), dec.cos() * ra.sin(), dec.sin());
    Vector3::new(
        eq.x,
        eq.y * eps.cos() + eq.z * eps.sin(),
        -eq.y * eps.sin() + eq.z * eps.cos(),
    )
}

/// Which column of the variational solution belongs to which parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Layout {
    /// Number of asteroids with a mass column.
    pub n_asteroids: usize,
}

impl Layout {
    /// Six columns per planet: its position (AU) and velocity (AU/day) at
    /// the epoch.
    pub const STATE: usize = 0;
    /// One column per planet: its mass, Earth masses.
    pub const PLANET_MASS: usize = 6 * N_PLANETS;
    /// The Sun's mass, Earth masses.
    pub const SUN_MASS: usize = Self::PLANET_MASS + N_PLANETS;
    /// The solar J2, in units of [`J2_UNIT`].
    pub const J2: usize = Self::SUN_MASS + 1;
    /// The mass of the Pluto system, Earth masses.
    pub const PLUTO: usize = Self::J2 + 1;
    /// The two main-belt rings, Earth masses.
    pub const MAIN_RING: usize = Self::PLUTO + 1;
    /// The two Kuiper-belt rings, Earth masses.
    pub const KUIPER_RING: usize = Self::MAIN_RING + 2;
    /// One column per asteroid: its mass as a fraction of the nominal one.
    pub const ASTEROID: usize = Self::KUIPER_RING + 2;

    /// The five canonical Planet X masses, Earth masses at 400 AU.
    pub fn tide(&self) -> usize {
        Self::ASTEROID + self.n_asteroids
    }

    pub fn n_columns(&self) -> usize {
        self.tide() + N_TIDE
    }
}

/// Acceleration (AU/day^2) at `r` from a uniform ring of one Earth mass and
/// radius `radius_au` in the ecliptic, centred on the origin (eq. 18).
pub fn ring_acceleration(r: &Vector3<f64>, radius_au: f64) -> Vector3<f64> {
    let mut sum = Vector3::zeros();
    for k in 0..RING_POINTS {
        let phi = std::f64::consts::TAU * k as f64 / RING_POINTS as f64;
        let d = Vector3::new(radius_au * phi.cos(), radius_au * phi.sin(), 0.0) - r;
        sum += d / d.norm().powi(3);
    }
    sum * (GM_SUN * EARTH_MASS_SOLAR / RING_POINTS as f64)
}

/// Eq. (19): acceleration (AU/day^2) at heliocentric `r` per [`J2_UNIT`] of
/// the Sun's J2, with the solar radius of DE430 (`ASUN` = 696000 km).
pub fn j2_acceleration(r: &Vector3<f64>, gm_sun: f64, pole: &Vector3<f64>) -> Vector3<f64> {
    let r2 = r.norm_squared();
    let zeta = r.dot(pole);
    let k = 1.5 * gm_sun * J2_UNIT * RADIUS_SUN_AU * RADIUS_SUN_AU / (r2 * r2 * r2.sqrt());
    k * ((5.0 * zeta * zeta / r2 - 1.0) * r - 2.0 * zeta * pole)
}

/// The integrator state: positions and velocities of the massive bodies, of
/// the test particles (Pluto, then the asteroids) and of every variational
/// column, as flat arrays.
pub struct Integrator {
    layout: Layout,
    gm: [f64; N_MASSIVE],
    n_test: usize,
    /// Nominal GM of each asteroid (the unit of its column), AU^3/day^2.
    asteroid_gm: Vec<f64>,
    pole: Vector3<f64>,
    /// Nominal values of the forcing parameters, as (column, value): these
    /// act on the massive bodies along the reference trajectory.
    nominal: Vec<(usize, f64)>,
    q: Vec<f64>,
    p: Vec<f64>,
    scratch: [Vec<f64>; 5],
    /// Days since the epoch.
    pub t_days: f64,
}

impl Integrator {
    /// Start from the epoch of `system`, with mass columns for its
    /// `n_asteroids` most massive asteroids.
    pub fn new(system: &SolarSystem, n_asteroids: usize) -> Self {
        let layout = Layout { n_asteroids };
        let ncol = layout.n_columns();
        let n_test = 1 + n_asteroids;
        let len = 3 * (N_MASSIVE + n_test) + 3 * N_MASSIVE * ncol;
        let mut q = vec![0.0; len];
        let mut p = vec![0.0; len];
        let mut gm = [0.0; N_MASSIVE];
        for (i, body) in system.massive.iter().enumerate() {
            gm[i] = body.gm;
            for k in 0..3 {
                q[3 * i + k] = body.pos[k];
                p[3 * i + k] = body.vel[k];
            }
        }
        let tests = std::iter::once(&system.pluto).chain(system.asteroids.iter().take(n_asteroids));
        for (i, body) in tests.enumerate() {
            for k in 0..3 {
                q[3 * (N_MASSIVE + i) + k] = body.pos[k];
                p[3 * (N_MASSIVE + i) + k] = body.vel[k];
            }
        }
        let off = 3 * (N_MASSIVE + n_test);
        for planet in 1..=N_PLANETS {
            for k in 0..3 {
                let col = Layout::STATE + 6 * (planet - 1) + k;
                q[off + (3 * planet + k) * ncol + col] = 1.0;
                p[off + (3 * planet + k) * ncol + col + 3] = 1.0;
            }
        }
        Self {
            layout,
            gm,
            n_test,
            asteroid_gm: system
                .asteroids
                .iter()
                .take(n_asteroids)
                .map(|a| a.gm)
                .collect(),
            pole: solar_pole(),
            nominal: Self::paper_nominal(system, n_asteroids),
            q,
            p,
            scratch: std::array::from_fn(|_| vec![0.0; len]),
            t_days: 0.0,
        }
    }

    /// The reference model of the paper: J2 = 2.2e-7 (Section 4.1), each
    /// Kuiper-belt ring at 1e-2 M_earth (Section 3.2), and Pluto and the
    /// asteroids at their DE430 masses. The main-belt rings have no stated
    /// nominal mass and are left at zero.
    fn paper_nominal(system: &SolarSystem, n_asteroids: usize) -> Vec<(usize, f64)> {
        let mut nominal = vec![
            (Layout::J2, J2_NOMINAL / J2_UNIT),
            (Layout::PLUTO, system.pluto.mass_earth()),
            (Layout::KUIPER_RING, KUIPER_RING_MASS_EARTH),
            (Layout::KUIPER_RING + 1, KUIPER_RING_MASS_EARTH),
        ];
        nominal.extend((0..n_asteroids).map(|i| (Layout::ASTEROID + i, 1.0)));
        nominal
    }

    /// Add `value` to the nominal value of the forcing parameter of column
    /// `column` (the J2, Pluto, ring, asteroid and tide columns).
    pub fn offset_nominal(&mut self, column: usize, value: f64) {
        assert!(column >= Layout::J2, "column {column} is not a forcing");
        self.nominal.push((column, value));
    }

    pub fn layout(&self) -> Layout {
        self.layout
    }

    /// Barycentric position of massive body `body`, AU.
    pub fn position(&self, body: usize) -> Vector3<f64> {
        Vector3::new(self.q[3 * body], self.q[3 * body + 1], self.q[3 * body + 2])
    }

    /// Barycentric velocity of massive body `body`, AU/day.
    pub fn velocity(&self, body: usize) -> Vector3<f64> {
        Vector3::new(self.p[3 * body], self.p[3 * body + 1], self.p[3 * body + 2])
    }

    /// Partial derivatives of coordinate `axis` of massive body `body` with
    /// respect to every column, AU per unit of the column.
    pub fn partials(&self, body: usize, axis: usize) -> &[f64] {
        let ncol = self.layout.n_columns();
        let off = 3 * (N_MASSIVE + self.n_test) + (3 * body + axis) * ncol;
        &self.q[off..off + ncol]
    }

    /// Second derivatives of everything in `q`.
    fn acceleration(&self, q: &[f64], out: &mut [f64]) {
        let ncol = self.layout.n_columns();
        let off = 3 * (N_MASSIVE + self.n_test);
        out.fill(0.0);
        let pos = |i: usize| Vector3::new(q[3 * i], q[3 * i + 1], q[3 * i + 2]);
        let (out_bodies, out_cols) = out.split_at_mut(off);
        let cols = &q[off..];
        let mut rows: Vec<&mut [f64]> = out_cols.chunks_mut(ncol).collect();
        let gm_earth = GM_SUN * EARTH_MASS_SOLAR;

        // The forcing of each column first, while the rows hold nothing
        // else: solar J2 on the planets, with the reaction on the Sun.
        let sun = pos(SUN);
        for i in 1..N_MASSIVE {
            let a = j2_acceleration(&(pos(i) - sun), self.gm[SUN], &self.pole);
            for k in 0..3 {
                rows[3 * i + k][Layout::J2] += a[k];
                rows[3 * SUN + k][Layout::J2] -= self.gm[i] / self.gm[SUN] * a[k];
            }
        }

        // Rings and tides about the barycentre.
        let tide_scale = gm_earth / D_X_AU.powi(3);
        let directions = canonical_directions();
        for i in 0..N_MASSIVE {
            let r = pos(i);
            for (n, radius) in MAIN_BELT_RING_RADII_AU.iter().enumerate() {
                let a = ring_acceleration(&r, *radius);
                for k in 0..3 {
                    rows[3 * i + k][Layout::MAIN_RING + n] += a[k];
                }
            }
            for (n, radius) in KUIPER_RING_RADII_AU.iter().enumerate() {
                let a = ring_acceleration(&r, *radius);
                for k in 0..3 {
                    rows[3 * i + k][Layout::KUIPER_RING + n] += a[k];
                }
            }
            for (n, dir) in directions.iter().enumerate() {
                let a = tide_scale * (3.0 * r.dot(dir) * dir - r);
                for k in 0..3 {
                    rows[3 * i + k][self.layout.tide() + n] += a[k];
                }
            }
        }

        // Test particles: pulled by the massive bodies, and each a forcing
        // of its own mass column.
        for t in 0..self.n_test {
            let rt = pos(N_MASSIVE + t);
            let (col, unit) = if t == 0 {
                (Layout::PLUTO, gm_earth)
            } else {
                (Layout::ASTEROID + t - 1, self.asteroid_gm[t - 1])
            };
            for i in 0..N_MASSIVE {
                let d = pos(i) - rt;
                let pull = d / d.norm().powi(3);
                for k in 0..3 {
                    out_bodies[3 * (N_MASSIVE + t) + k] += self.gm[i] * pull[k];
                    rows[3 * i + k][col] -= unit * pull[k];
                }
            }
        }

        // The nominal values of the forcing parameters act on the bodies.
        for (row, acc) in rows.iter().zip(out_bodies.iter_mut()) {
            for (c, value) in &self.nominal {
                *acc += value * row[*c];
            }
        }

        // Massive bodies on each other, with the tidal coupling of their
        // variational columns.
        for i in 0..N_MASSIVE {
            for j in (i + 1)..N_MASSIVE {
                let d = pos(j) - pos(i);
                let r2 = d.norm_squared();
                let inv_r3 = 1.0 / (r2 * r2.sqrt());
                let pull = d * inv_r3;
                for k in 0..3 {
                    out_bodies[3 * i + k] += self.gm[j] * pull[k];
                    out_bodies[3 * j + k] -= self.gm[i] * pull[k];
                }
                let three_inv_r5 = 3.0 * inv_r3 / r2;
                let (lo, hi) = rows.split_at_mut(3 * j);
                let ai = &mut lo[3 * i..3 * i + 3];
                let aj = &mut hi[..3];
                let (ci, cj) = (&cols[3 * i * ncol..], &cols[3 * j * ncol..]);
                let (gi, gj) = (self.gm[i], self.gm[j]);
                for c in 0..ncol {
                    let ex = cj[c] - ci[c];
                    let ey = cj[ncol + c] - ci[ncol + c];
                    let ez = cj[2 * ncol + c] - ci[2 * ncol + c];
                    let s = (d.x * ex + d.y * ey + d.z * ez) * three_inv_r5;
                    let tx = ex * inv_r3 - s * d.x;
                    let ty = ey * inv_r3 - s * d.y;
                    let tz = ez * inv_r3 - s * d.z;
                    ai[0][c] += gj * tx;
                    ai[1][c] += gj * ty;
                    ai[2][c] += gj * tz;
                    aj[0][c] -= gi * tx;
                    aj[1][c] -= gi * ty;
                    aj[2][c] -= gi * tz;
                }
                // A unit of mass (one Earth mass) added to body j pulls i,
                // and the reverse. The Sun is body 0, planet p is body p.
                let col_of = |b: usize| {
                    if b == SUN {
                        Layout::SUN_MASS
                    } else {
                        Layout::PLANET_MASS + b - 1
                    }
                };
                for k in 0..3 {
                    ai[k][col_of(j)] += gm_earth * pull[k];
                    aj[k][col_of(i)] -= gm_earth * pull[k];
                }
            }
        }
    }

    /// One Runge-Kutta step of `h` days (negative to go back in time).
    pub fn step(&mut self, h: f64) {
        let n = self.q.len();
        let [mut k1, mut k2, mut k3, mut k4, mut stage] = std::mem::take(&mut self.scratch);
        self.acceleration(&self.q, &mut k1);
        for (s, (q, p)) in stage.iter_mut().zip(self.q.iter().zip(&self.p)) {
            *s = q + 0.5 * h * p;
        }
        self.acceleration(&stage, &mut k2);
        for i in 0..n {
            stage[i] = self.q[i] + 0.5 * h * self.p[i] + 0.25 * h * h * k1[i];
        }
        self.acceleration(&stage, &mut k3);
        for i in 0..n {
            stage[i] = self.q[i] + h * self.p[i] + 0.5 * h * h * k2[i];
        }
        self.acceleration(&stage, &mut k4);
        for i in 0..n {
            self.q[i] += h * self.p[i] + h * h / 6.0 * (k1[i] + k2[i] + k3[i]);
            self.p[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
        self.scratch = [k1, k2, k3, k4, stage];
        self.t_days += h;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    /// A ring pulls an interior body outward in the plane and toward the
    /// plane off it, with the quadrupole strength `G m r / (2 R^3)`, and an
    /// exterior body inward like a point mass.
    #[test]
    fn ring_acceleration_limits() {
        let gm = GM_SUN * EARTH_MASS_SOLAR;
        let radius = 40.0;
        let a = ring_acceleration(&Vector3::new(0.4, 0.0, 0.0), radius);
        assert_relative_eq!(a.x, gm * 0.4 / (2.0 * radius.powi(3)), max_relative = 1e-3);
        let b = ring_acceleration(&Vector3::new(0.0, 0.0, 0.4), radius);
        assert_relative_eq!(b.z, -gm * 0.4 / radius.powi(3), max_relative = 1e-3);
        let far = ring_acceleration(&Vector3::new(300.0, 0.0, 0.0), 3.0);
        assert_relative_eq!(far.x, -gm / 300.0_f64.powi(2), max_relative = 1e-3);
    }

    const STEPS: usize = 3000;
    const SATURN: usize = 6;
    const MARS: usize = 4;

    fn run(system: &SolarSystem, offset: Option<(usize, f64)>) -> Integrator {
        let mut integrator = Integrator::new(system, 2);
        if let Some((column, value)) = offset {
            integrator.offset_nominal(column, value);
        }
        for _ in 0..STEPS {
            integrator.step(1.0);
        }
        integrator
    }

    fn column(integrator: &Integrator, body: usize, column: usize) -> Vector3<f64> {
        Vector3::from_fn(|k, _| integrator.partials(body, k)[column])
    }

    /// The state and mass columns match central differences of the N-body
    /// integration: Saturn displaced by 1e-5 AU either way, and Jupiter
    /// made ten Earth masses heavier or lighter, move Saturn as the columns
    /// say. (Smaller changes drown in the rounding of an 8-year orbit.)
    #[test]
    fn state_and_mass_columns_match_finite_differences() {
        let system = SolarSystem::archived();
        let base = run(&system, None);
        let saturn_with = |change: &dyn Fn(&mut SolarSystem)| {
            let mut changed = system.clone();
            change(&mut changed);
            run(&changed, None).position(SATURN)
        };

        let eps = 1.0e-5;
        let fd = (saturn_with(&|s| s.massive[SATURN].pos.x += eps)
            - saturn_with(&|s| s.massive[SATURN].pos.x -= eps))
            / (2.0 * eps);
        let col = column(&base, SATURN, Layout::STATE + 6 * (SATURN - 1));
        assert!(col.norm() > 1.0);
        assert_relative_eq!(fd, col, epsilon = 1e-6 * col.norm());

        let dm = 10.0;
        let dgm = dm * GM_SUN * EARTH_MASS_SOLAR;
        let fd = (saturn_with(&|s| s.massive[5].gm += dgm)
            - saturn_with(&|s| s.massive[5].gm -= dgm))
            / (2.0 * dm);
        let col = column(&base, SATURN, Layout::PLANET_MASS + 4);
        assert!(col.norm() > 0.0);
        assert_relative_eq!(fd, col, epsilon = 1e-5 * col.norm());
    }

    /// The forcing columns match central differences too: a canonical
    /// Planet X of 1e5 Earth masses, and Ceres at 100 times its mass.
    #[test]
    fn forcing_columns_match_finite_differences() {
        let system = SolarSystem::archived();
        let base = run(&system, None);
        let tide = base.layout().tide() + 2;
        let (plus, minus) = (
            run(&system, Some((tide, 1.0e5))),
            run(&system, Some((tide, -1.0e5))),
        );
        for body in [EARTH, MARS, SATURN] {
            let fd = (plus.position(body) - minus.position(body)) / 2.0e5;
            let col = column(&base, body, tide);
            assert_relative_eq!(fd, col, epsilon = 1e-6 * col.norm());
        }
        // 5 M_earth moves Saturn by some hundreds of metres in 8 years
        // (eq. 3 gives 500 m x (9.5/5.2) x (8.2/12)^2 for a steady pull).
        let shift_m = 5.0 * column(&base, SATURN, tide).norm() * p9_core::constants::AU_M;
        assert!((100.0..1500.0).contains(&shift_m), "{shift_m} m");

        let ceres = Layout::ASTEROID;
        let (plus, minus) = (
            run(&system, Some((ceres, 100.0))),
            run(&system, Some((ceres, -100.0))),
        );
        let fd = (plus.position(MARS) - minus.position(MARS)) / 200.0;
        let col = column(&base, MARS, ceres);
        assert_relative_eq!(fd, col, epsilon = 1e-6 * col.norm());
    }

    /// Well inside it, a ring of mass m and radius R acts as a Planet X at
    /// the ecliptic pole with `M / d^3 = -m / (2 R^3)`: the degeneracy that
    /// limits the forecast at the poles.
    #[test]
    fn kuiper_ring_mimics_a_polar_planet_x() {
        let system = SolarSystem::archived();
        let base = run(&system, None);
        let dirs = canonical_directions();
        // The pole's tidal tensor over the five canonical ones: solve by
        // matching the tide at three points.
        let pole = Vector3::new(0.0, 0.0, 1.0);
        let tide = |n: &Vector3<f64>, r: &Vector3<f64>| 3.0 * r.dot(n) * n - r;
        let probes = [
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 1.0, 1.0),
            Vector3::new(1.0, 1.0, 0.0),
            Vector3::new(1.0, 0.0, 1.0),
        ];
        let rows = nalgebra::DMatrix::from_fn(12, 5, |i, j| tide(&dirs[j], &probes[i / 3])[i % 3]);
        let rhs = nalgebra::DVector::from_fn(12, |i, _| tide(&pole, &probes[i / 3])[i % 3]);
        let a = rows.svd(true, true).solve(&rhs, 1e-12).unwrap();
        let radius = KUIPER_RING_RADII_AU[0];
        let scale = -0.5 * (D_X_AU / radius).powi(3);
        let mut polar = Vector3::zeros();
        for (k, ak) in a.iter().enumerate() {
            polar += *ak * column(&base, MARS, base.layout().tide() + k);
        }
        let ring = column(&base, MARS, Layout::KUIPER_RING);
        assert_relative_eq!(ring, scale * polar, epsilon = 1e-2 * ring.norm());
    }

    /// The Sun's pole is 7.25 deg from the ecliptic pole (the inclination of
    /// the solar equator), and J2 pulls inward in the equatorial plane.
    #[test]
    fn solar_pole_and_j2() {
        let pole = solar_pole();
        assert_relative_eq!(pole.norm(), 1.0, epsilon = 1e-12);
        let tilt = pole.z.acos().to_degrees();
        assert!((7.0..7.5).contains(&tilt), "tilt {tilt}");
        let in_plane = Vector3::new(pole.y, -pole.x, 0.0).normalize();
        let a = j2_acceleration(&in_plane, GM_SUN, &pole);
        assert!(a.dot(&in_plane) < 0.0);
        let expected = 1.5 * GM_SUN * J2_UNIT * RADIUS_SUN_AU.powi(2);
        assert_relative_eq!(-a.dot(&in_plane), expected, max_relative = 1e-12);
    }
}
