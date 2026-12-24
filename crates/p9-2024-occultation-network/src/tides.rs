//! What the tidal field of a distant point mass does to a small body.
//!
//! A mass M_X at distance d ≫ a in the orbital plane, direction û, adds the
//! acceleration k [3 (r·û) û − r] with k = G M_X / d³. Two numbers set the
//! size of everything: ε = k / n² = (M_X / M_sun)(a / d)³ and ε a.
//!
//! * A circular orbit is forced at twice the orbital frequency (Hill's
//!   "variation"): δr = −ε a cos 2φ, along-track (11/8) ε a sin 2φ, with φ
//!   the longitude from û.
//! * An eccentric orbit precesses at ϖ̇ = (ε n / 4)(3 + 15 cos 2Δ)√(1−e²),
//!   Δ the angle of perihelion from û; averaged over Δ this is
//!   (3/4) ε n √(1−e²). A rotation of the ellipse by Δϖ moves the body by
//!   up to 2 a e Δϖ along the track and a e Δϖ radially.
//! * A body that barely moves in the survey (a trans-Neptunian object)
//!   simply accelerates: at most 2 k r T² / 2.
//!
//! [`TideRun`] integrates the deviation from the Kepler orbit directly
//! (Encke's method with the solar tidal tensor, RK4) to check the first
//! two.

use nalgebra::{Matrix2, Vector2};
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN, TWO_PI, YEAR_DAYS};

/// A distant perturber in the orbital plane.
#[derive(Debug, Clone, Copy)]
pub struct PlanetX {
    pub mass_earth: f64,
    pub distance_au: f64,
}

impl PlanetX {
    /// GM (AU³/day²).
    pub fn gm(&self) -> f64 {
        self.mass_earth * EARTH_MASS_SOLAR * GM_SUN
    }

    /// Tidal constant k = G M_X / d³ (day⁻²).
    pub fn tidal_constant(&self) -> f64 {
        self.gm() / self.distance_au.powi(3)
    }

    /// ε = (M_X / M_sun)(a / d)³.
    pub fn epsilon(&self, a_au: f64) -> f64 {
        self.mass_earth * EARTH_MASS_SOLAR * (a_au / self.distance_au).powi(3)
    }

    /// Radial amplitude ε a of the forced twice-per-orbit oscillation (m).
    pub fn quadrupole_radial_m(&self, a_au: f64) -> f64 {
        self.epsilon(a_au) * a_au * AU_M
    }

    /// Its along-track amplitude, (11/8) ε a (m).
    pub fn quadrupole_along_track_m(&self, a_au: f64) -> f64 {
        11.0 / 8.0 * self.quadrupole_radial_m(a_au)
    }

    /// Apsidal precession rate for perihelion at angle `delta` from the
    /// perturber (rad/day).
    pub fn precession_rate(&self, a_au: f64, e: f64, delta: f64) -> f64 {
        0.25 * self.epsilon(a_au)
            * mean_motion(a_au)
            * (3.0 + 15.0 * (2.0 * delta).cos())
            * (1.0 - e * e).sqrt()
    }

    /// The same averaged over the perihelion direction (rad/day).
    pub fn mean_precession_rate(&self, a_au: f64, e: f64) -> f64 {
        0.75 * self.epsilon(a_au) * mean_motion(a_au) * (1.0 - e * e).sqrt()
    }

    /// Largest along-track displacement from the mean precession over
    /// `years`, per unit eccentricity (m): 2 a Δϖ.
    pub fn precession_shift_m_per_e(&self, a_au: f64, years: f64) -> f64 {
        2.0 * a_au * AU_M * self.mean_precession_rate(a_au, 0.0) * years * YEAR_DAYS
    }

    /// Largest tidal acceleration on a body `r_au` from the Sun, 2 k r
    /// (m/s²).
    pub fn tidal_acceleration_m_s2(&self, r_au: f64) -> f64 {
        2.0 * self.tidal_constant() * r_au * AU_M / (DAY_S * DAY_S)
    }

    /// The planet's whole pull at the Sun, G M_X / d² (m/s²). Not
    /// observable from inside the solar system: everything falls together.
    pub fn direct_acceleration_m_s2(&self) -> f64 {
        self.gm() / self.distance_au.powi(2) * AU_M / (DAY_S * DAY_S)
    }
}

/// Displacement a T² / 2 of a body under constant acceleration (m).
pub fn drift_m(acceleration_m_s2: f64, years: f64) -> f64 {
    let t = years * YEAR_DAYS * DAY_S;
    0.5 * acceleration_m_s2 * t * t
}

/// Mean motion at `a_au` (rad/day).
pub fn mean_motion(a_au: f64) -> f64 {
    (GM_SUN / a_au.powi(3)).sqrt()
}

/// Result of integrating a tidally perturbed orbit.
#[derive(Debug, Clone, Copy)]
pub struct TideRun {
    /// Amplitude of the radial deviation at twice the orbital frequency,
    /// in phase with cos 2φ (AU, signed).
    pub radial_cos2: f64,
    /// Rotation of the eccentricity vector over the run (rad).
    pub apsidal_rotation: f64,
    /// Duration (days).
    pub duration_days: f64,
}

#[derive(Clone, Copy)]
struct State {
    r: Vector2<f64>,
    v: Vector2<f64>,
    dr: Vector2<f64>,
    dv: Vector2<f64>,
}

fn derivative(s: &State, k: f64) -> State {
    let r2 = s.r.norm_squared();
    let r = r2.sqrt();
    let solar_tide =
        (3.0 * s.r * s.r.transpose() - r2 * Matrix2::identity()) * (GM_SUN / (r2 * r2 * r));
    // Perturber along +x: k [3 x x̂ − r], at the perturbed position.
    let p = s.r + s.dr;
    let planet_tide = k * Vector2::new(2.0 * p.x, -p.y);
    State {
        r: s.v,
        v: -GM_SUN * s.r / (r2 * r),
        dr: s.dv,
        dv: solar_tide * s.dr + planet_tide,
    }
}

fn shifted(s: &State, d: &State, h: f64) -> State {
    State {
        r: s.r + h * d.r,
        v: s.v + h * d.v,
        dr: s.dr + h * d.dr,
        dv: s.dv + h * d.dv,
    }
}

fn rk4(s: &State, h: f64, k: f64) -> State {
    let k1 = derivative(s, k);
    let k2 = derivative(&shifted(s, &k1, 0.5 * h), k);
    let k3 = derivative(&shifted(s, &k2, 0.5 * h), k);
    let k4 = derivative(&shifted(s, &k3, h), k);
    let mix = |a: Vector2<f64>, b: Vector2<f64>, c: Vector2<f64>, d: Vector2<f64>| {
        (a + 2.0 * b + 2.0 * c + d) * (h / 6.0)
    };
    State {
        r: s.r + mix(k1.r, k2.r, k3.r, k4.r),
        v: s.v + mix(k1.v, k2.v, k3.v, k4.v),
        dr: s.dr + mix(k1.dr, k2.dr, k3.dr, k4.dr),
        dv: s.dv + mix(k1.dv, k2.dv, k3.dv, k4.dv),
    }
}

/// First-order change of the eccentricity vector
/// e = [(v² − μ/r) r − (r·v) v] / μ for a deviation (δr, δv).
fn eccentricity_change(s: &State) -> Vector2<f64> {
    let r = s.r.norm();
    let (rv, v2) = (s.r.dot(&s.v), s.v.norm_squared());
    ((2.0 * s.v.dot(&s.dv) + GM_SUN * s.r.dot(&s.dr) / r.powi(3)) * s.r + (v2 - GM_SUN / r) * s.dr
        - (s.dr.dot(&s.v) + s.r.dot(&s.dv)) * s.v
        - rv * s.dv)
        / GM_SUN
}

/// Integrate an orbit of semi-major axis `a_au` and eccentricity `e`, with
/// perihelion at angle `delta` from the perturber, for `orbits` whole
/// periods starting at perihelion.
pub fn integrate(planet: &PlanetX, a_au: f64, e: f64, delta: f64, orbits: usize) -> TideRun {
    let k = planet.tidal_constant();
    let n = mean_motion(a_au);
    let steps_per_orbit = 4000;
    let h = TWO_PI / n / steps_per_orbit as f64;
    let q = a_au * (1.0 - e);
    let speed = (GM_SUN * (1.0 + e) / q).sqrt();
    let (sin_d, cos_d) = delta.sin_cos();
    let perihelion = Vector2::new(cos_d, sin_d);
    let along = Vector2::new(-sin_d, cos_d);
    let mut s = State {
        r: q * perihelion,
        v: speed * along,
        dr: Vector2::zeros(),
        dv: Vector2::zeros(),
    };
    let total = orbits * steps_per_orbit;
    let mut projection = 0.0;
    for _ in 0..total {
        s = rk4(&s, h, k);
        let rhat = s.r / s.r.norm();
        let phi = rhat.y.atan2(rhat.x);
        projection += s.dr.dot(&rhat) * (2.0 * phi).cos();
    }
    let de = eccentricity_change(&s);
    TideRun {
        radial_cos2: 2.0 * projection / total as f64,
        apsidal_rotation: if e > 0.0 { de.dot(&along) / e } else { 0.0 },
        duration_days: total as f64 * h,
    }
}
