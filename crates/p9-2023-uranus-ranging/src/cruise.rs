//! The simplified solar system of Section 2.3 and the range-rate series.
//!
//! The Sun sits at the origin, Jupiter, Saturn, Uranus and Neptune move on
//! fixed Kepler orbits (the paper samples HORIZONS; either way they are
//! "not integrated"), Planet 9 is a fixed point, and the spacecraft is
//! integrated with a kick-drift-kick leapfrog. The observable is the
//! Earth-spacecraft range rate once a day.

use nalgebra::{Matrix3, Vector3};
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN, J2000};
use p9_core::coords::observer::{CircularEarth, EarthProvider, EarthState, Timescale};
use p9_core::coords::sky::equatorial_to_ecliptic;
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::types::{cartesian_to_elements, elements_to_cartesian, OrbitalElements};

/// Number of fitted parameters.
pub const N_PARAMS: usize = 9;
/// Index of GM_sun; the giant planets follow in the order J, S, U, N.
pub const I_SUN: usize = 0;
pub const I_JUPITER: usize = 1;
pub const I_SATURN: usize = 2;
pub const I_URANUS: usize = 3;
pub const I_NEPTUNE: usize = 4;
/// Index of GM of Planet 9.
pub const I_GM9: usize = 5;
/// Index of the heliocentric distance of Planet 9 (AU).
pub const I_D9: usize = 6;
/// Index of its right ascension (rad).
pub const I_RA: usize = 7;
/// Index of its declination (rad).
pub const I_DEC: usize = 8;

/// The nine parameters: GM in AU³/day², distance in AU, angles in radians.
pub type Params = [f64; N_PARAMS];

/// Fiducial parameters for a Planet 9 of `mass_earth` at `d9_au` towards
/// (`ra_deg`, `dec_deg`).
pub fn fiducial_params(mass_earth: f64, d9_au: f64, ra_deg: f64, dec_deg: f64) -> Params {
    let planets = giant_planets_j2000();
    [
        GM_SUN,
        planets[0].gm,
        planets[1].gm,
        planets[2].gm,
        planets[3].gm,
        mass_earth * EARTH_MASS_SOLAR * GM_SUN,
        d9_au,
        ra_deg.to_radians(),
        dec_deg.to_radians(),
    ]
}

/// Which pull of Planet 9 enters the equations of motion.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Model {
    /// On the spacecraft only, as in the paper (Eq. 2 and Section 2.3).
    Direct,
    /// On the spacecraft minus on the Sun: what a tracking station that is
    /// itself falling towards Planet 9 can see.
    Tidal,
}

/// Julian date (TT) of 0h on a Gregorian calendar date.
pub fn julian_date(year: i32, month: u32, day: u32) -> f64 {
    let (y, m) = if month <= 2 {
        (year - 1, month + 12)
    } else {
        (year, month)
    };
    let a = (y as f64 / 100.0).floor();
    let b = 2.0 - a + (a / 4.0).floor();
    (365.25 * (y as f64 + 4716.0)).floor() + (30.6001 * (m as f64 + 1.0)).floor() + day as f64 + b
        - 1524.5
}

/// Radius of the sphere of influence a (m/M)^(2/5) (AU).
pub fn sphere_of_influence_au(a_au: f64, mass_ratio: f64) -> f64 {
    a_au * mass_ratio.powf(0.4)
}

/// A nine-year cruise with everything that does not depend on the fitted
/// parameters computed once.
pub struct Cruise {
    /// Integrator step (days).
    pub step_days: f64,
    /// Leapfrog steps between two observations.
    pub steps_per_sample: usize,
    /// Number of observations.
    pub n_samples: usize,
    /// Heliocentric ecliptic positions of J, S, U, N at every step (AU).
    planets: Vec<[Vector3<f64>; 4]>,
    /// Earth state at every observation.
    earth: Vec<EarthState>,
    /// Spacecraft position at the first observation (AU).
    pub r0: Vector3<f64>,
    /// Spacecraft velocity at the first observation (AU/day).
    pub v0: Vector3<f64>,
    pub model: Model,
}

impl Cruise {
    /// The cruise of Fig. 1: from Jupiter's sphere of influence on
    /// 20 Dec 2035 to Uranus's on 12 Dec 2044, observed once a day, with
    /// the initial velocity solved for under the fiducial `params`.
    pub fn uranus_orbiter_and_probe(params: &Params, model: Model) -> Self {
        let jd0 = julian_date(2035, 12, 20);
        let jd1 = julian_date(2044, 12, 12);
        let steps_per_sample = 4;
        let step_days = 1.0 / steps_per_sample as f64;
        let n_days = (jd1 - jd0).round() as usize;
        let n_steps = n_days * steps_per_sample;

        let bodies = giant_planets_j2000();
        let elements: Vec<(OrbitalElements, f64)> = bodies
            .iter()
            .map(|b| {
                let gm = GM_SUN + b.gm;
                (cartesian_to_elements(&b.state, gm), gm)
            })
            .collect();
        let planet_at = |k: usize, t_days: f64| -> Vector3<f64> {
            let (el, gm) = elements[k];
            let moved = OrbitalElements {
                mean_anomaly: el.mean_anomaly + el.mean_motion(gm) * t_days,
                ..el
            };
            elements_to_cartesian(&moved, gm).pos
        };
        let t_start = jd0 - J2000;
        let planets: Vec<[Vector3<f64>; 4]> = (0..=n_steps)
            .map(|i| {
                let t = t_start + i as f64 * step_days;
                [
                    planet_at(0, t),
                    planet_at(1, t),
                    planet_at(2, t),
                    planet_at(3, t),
                ]
            })
            .collect();

        let timescale = Timescale::default();
        let mut earth_model = CircularEarth;
        let earth: Vec<EarthState> = (0..=n_days)
            .map(|d| earth_model.earth_state(&timescale.tt_jd(jd0 + d as f64, None)))
            .collect();

        // Start one sphere of influence outside Jupiter, end one inside
        // Uranus, both on the Sun-planet line.
        let jupiter = planets[0][0];
        let uranus = planets[n_steps][2];
        let soi_j = sphere_of_influence_au(jupiter.norm(), bodies[0].mass);
        let soi_u = sphere_of_influence_au(uranus.norm(), bodies[2].mass);
        let r0 = jupiter * (1.0 + soi_j / jupiter.norm());
        let target = uranus * (1.0 - soi_u / uranus.norm());

        let mut cruise = Self {
            step_days,
            steps_per_sample,
            n_samples: n_days + 1,
            planets,
            earth,
            r0,
            v0: (target - r0) / (jd1 - jd0),
            model,
        };
        cruise.shoot(params, &target);
        cruise
    }

    /// Duration of the cruise (days).
    pub fn duration_days(&self) -> f64 {
        (self.n_samples - 1) as f64
    }

    /// Acceleration of the spacecraft at step `i` (AU/day²).
    fn acceleration(
        &self,
        r: &Vector3<f64>,
        i: usize,
        p: &Params,
        r9: &Vector3<f64>,
    ) -> Vector3<f64> {
        let mut a = -p[I_SUN] * r / r.norm().powi(3);
        for (k, planet) in self.planets[i].iter().enumerate() {
            let d = r - planet;
            a -= p[I_JUPITER + k] * d / d.norm().powi(3);
        }
        let d = r - r9;
        a -= p[I_GM9] * d / d.norm().powi(3);
        if self.model == Model::Tidal {
            a -= p[I_GM9] * r9 / r9.norm().powi(3);
        }
        a
    }

    /// Spacecraft states at every observation.
    pub fn trajectory(&self, p: &Params) -> Vec<(Vector3<f64>, Vector3<f64>)> {
        let r9 = planet9_position(p);
        let h = self.step_days;
        let (mut r, mut v) = (self.r0, self.v0);
        let mut a = self.acceleration(&r, 0, p, &r9);
        let mut out = Vec::with_capacity(self.n_samples);
        out.push((r, v));
        for i in 0..(self.n_samples - 1) * self.steps_per_sample {
            v += 0.5 * h * a;
            r += h * v;
            a = self.acceleration(&r, i + 1, p, &r9);
            v += 0.5 * h * a;
            if (i + 1) % self.steps_per_sample == 0 {
                out.push((r, v));
            }
        }
        out
    }

    /// Earth-spacecraft range rate at every observation (m/s).
    pub fn range_rates(&self, p: &Params) -> Vec<f64> {
        self.trajectory(p)
            .iter()
            .zip(&self.earth)
            .map(|((r, v), (re, ve))| {
                let los = r - re;
                (v - ve).dot(&los) / los.norm() * AU_M / DAY_S
            })
            .collect()
    }

    /// Newton iteration on the initial velocity so that the arc ends at
    /// `target`.
    fn shoot(&mut self, p: &Params, target: &Vector3<f64>) {
        let end = |c: &Self| c.trajectory(p).last().map(|s| s.0).unwrap_or(c.r0);
        let dv = 1.0e-7;
        for _ in 0..30 {
            let miss = end(self) - target;
            if miss.norm() < 1.0e-10 {
                break;
            }
            let base = end(self);
            let mut jac = Matrix3::zeros();
            for k in 0..3 {
                let saved = self.v0;
                self.v0[k] += dv;
                jac.set_column(k, &((end(self) - base) / dv));
                self.v0 = saved;
            }
            match jac.lu().solve(&miss) {
                Some(step) => self.v0 -= step,
                None => break,
            }
        }
    }
}

/// Heliocentric ecliptic position of Planet 9 for a parameter vector (AU).
pub fn planet9_position(p: &Params) -> Vector3<f64> {
    let (lon, lat) = equatorial_to_ecliptic(p[I_RA], p[I_DEC]);
    p[I_D9] * Vector3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())
}
