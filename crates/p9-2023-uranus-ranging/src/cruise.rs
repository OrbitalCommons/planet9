//! The simplified solar system of Section 2.3 and the range-rate series.
//!
//! The Sun sits at the origin, Jupiter, Saturn, Uranus and Neptune are
//! "not integrated, but rather sampled ... from the JPL HORIZONS database"
//! ([`crate::ephemeris`]), Planet 9 is a fixed point, and the spacecraft is
//! integrated with a kick-drift-kick leapfrog (the paper's "symplectic
//! integrator"). The observable is the Earth-spacecraft range rate once a
//! day.
//!
//! The paper gives two timestamps (Fig. 1: 20 Dec 2035 and 12 Dec 2044) and
//! says tracking "begins from the moment it exits Jupiter's sphere of
//! influence and ends when it reaches Uranus". Its companion paper (Zwick,
//! Soyuer & Bucko 2022, Section 2.1), whose pipeline this one reuses, is
//! explicit about the start: the spacecraft "are initialised just outside
//! Jupiter's sphere of influence opposite to the Sun", with the velocity
//! chosen so that they "arrive at the ice giants at the given timestamps".
//! That is the arc built here.

use crate::ephemeris::{Ephemeris, State};
use nalgebra::{Matrix3, Vector3};
use p9_core::constants::{
    AU_M, DAY_S, EARTH_MASS_SOLAR, GM_JUPITER, GM_NEPTUNE, GM_SATURN, GM_SUN, GM_URANUS,
    MASS_JUPITER_SOLAR, MASS_URANUS_SOLAR,
};
use p9_core::coords::sky::equatorial_to_ecliptic;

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
    [
        GM_SUN,
        GM_JUPITER,
        GM_SATURN,
        GM_URANUS,
        GM_NEPTUNE,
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

/// From where the radial velocity is measured. The paper says "the
/// Earth-spacecraft radio link" and does not say whether its simulated
/// signal includes the Earth's motion.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Observer {
    /// Range rate from the Earth at its HORIZONS position (adopted).
    Earth,
    /// Radial velocity from the Sun.
    Sun,
}

/// Radius of the sphere of influence a (m/M)^(2/5) (AU).
pub fn sphere_of_influence_au(a_au: f64, mass_ratio: f64) -> f64 {
    a_au * mass_ratio.powf(0.4)
}

/// Leapfrog steps between two daily observations.
const STEPS_PER_DAY: usize = 1;

/// How closely the arc must end on its target: 1e-9 AU is 150 m.
const SHOOTING_TOLERANCE_AU: f64 = 1.0e-9;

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
    /// Observer state at every observation.
    observer: Vec<State>,
    /// Spacecraft position at the first observation (AU).
    pub r0: Vector3<f64>,
    /// Spacecraft velocity at the first observation (AU/day).
    pub v0: Vector3<f64>,
    pub model: Model,
}

impl Cruise {
    /// The cruise of Fig. 1, seen from the Earth.
    pub fn uranus_orbiter_and_probe(params: &Params, model: Model) -> Self {
        Self::with_observer(params, model, Observer::Earth)
    }

    /// The cruise of Fig. 1: from just outside Jupiter's sphere of
    /// influence, opposite to the Sun, on 20 Dec 2035 to Uranus's on
    /// 12 Dec 2044, observed once a day, with the initial velocity solved
    /// for under the fiducial `params`.
    pub fn with_observer(params: &Params, model: Model, observer: Observer) -> Self {
        let eph = Ephemeris::load();
        let n_days = eph.span_days();
        let step_days = 1.0 / STEPS_PER_DAY as f64;
        let n_steps = n_days * STEPS_PER_DAY;

        let planets: Vec<[Vector3<f64>; 4]> = (0..=n_steps)
            .map(|i| std::array::from_fn(|k| eph.giant_position(k, i as f64 * step_days)))
            .collect();
        let observer: Vec<State> = (0..=n_days)
            .map(|d| match observer {
                Observer::Earth => eph.earth(d),
                Observer::Sun => (Vector3::zeros(), Vector3::zeros()),
            })
            .collect();

        let jupiter = planets[0][0];
        let uranus = planets[n_steps][2];
        let soi_j = sphere_of_influence_au(jupiter.norm(), MASS_JUPITER_SOLAR);
        let soi_u = sphere_of_influence_au(uranus.norm(), MASS_URANUS_SOLAR);
        let r0 = jupiter * (1.0 + soi_j / jupiter.norm());
        let target = uranus * (1.0 - soi_u / uranus.norm());

        let mut cruise = Self {
            step_days,
            steps_per_sample: STEPS_PER_DAY,
            n_samples: n_days + 1,
            planets,
            observer,
            r0,
            v0: (target - r0) / n_days as f64,
            model,
        };
        let miss = cruise.shoot(params, &target);
        assert!(
            miss < SHOOTING_TOLERANCE_AU,
            "the arc misses Uranus by {miss} AU"
        );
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
        let pull = |gm: f64, d: Vector3<f64>| {
            let d2 = d.norm_squared();
            d * (-gm / (d2 * d2.sqrt()))
        };
        let mut a = pull(p[I_SUN], *r);
        for (k, planet) in self.planets[i].iter().enumerate() {
            a += pull(p[I_JUPITER + k], r - planet);
        }
        a += pull(p[I_GM9], r - r9);
        if self.model == Model::Tidal {
            a += pull(p[I_GM9], *r9);
        }
        a
    }

    /// Spacecraft states at every observation.
    pub fn trajectory(&self, p: &Params) -> Vec<State> {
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

    /// Observer-spacecraft range rate at every observation (m/s).
    pub fn range_rates(&self, p: &Params) -> Vec<f64> {
        self.trajectory(p)
            .iter()
            .zip(&self.observer)
            .map(|((r, v), (re, ve))| {
                let los = r - re;
                (v - ve).dot(&los) / los.norm() * AU_M / DAY_S
            })
            .collect()
    }

    /// Damped Newton iteration on the initial velocity so that the arc ends
    /// at `target`. A full Newton step from the straight-line guess can
    /// overshoot onto an escape orbit, so a step is halved until it brings
    /// the end point closer. Returns the final miss (AU).
    fn shoot(&mut self, p: &Params, target: &Vector3<f64>) -> f64 {
        let end = |c: &Self| c.trajectory(p).last().map(|s| s.0).unwrap_or(c.r0);
        let dv = 1.0e-7;
        let mut base = end(self);
        for _ in 0..60 {
            let miss = base - target;
            if miss.norm() < SHOOTING_TOLERANCE_AU {
                break;
            }
            let start = self.v0;
            let mut jac = Matrix3::zeros();
            for k in 0..3 {
                self.v0 = start;
                self.v0[k] += dv;
                jac.set_column(k, &((end(self) - base) / dv));
            }
            let Some(step) = jac.lu().solve(&miss) else {
                self.v0 = start;
                break;
            };
            let mut scale = 1.0;
            loop {
                self.v0 = start - scale * step;
                let trial = end(self);
                if (trial - target).norm() < miss.norm() || scale < 1.0e-6 {
                    base = trial;
                    break;
                }
                scale *= 0.5;
            }
        }
        (base - target).norm()
    }
}

/// Heliocentric ecliptic position of Planet 9 for a parameter vector (AU).
pub fn planet9_position(p: &Params) -> Vector3<f64> {
    let (lon, lat) = equatorial_to_ecliptic(p[I_RA], p[I_DEC]);
    p[I_D9] * Vector3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())
}
