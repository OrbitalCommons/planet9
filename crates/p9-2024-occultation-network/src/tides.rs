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
//! # The two numbers of the paper that differ from these
//!
//! **"≈ ±10 cm on each orbit" (Section 3.4).** Gomes et al. (2023) Eq. (9)
//! estimates the oscillation as a_tidal / (4 Ω²) = ε d_T / 4, "≈ 6 m" for
//! 5 Earth masses at 400 AU and 5.2 AU, and say along-track epicycles are
//! twice the radial ones. Moved to 800 AU and 2.6 AU with the d_T⁴ scaling
//! this is 4.7 cm radially and 9.4 cm along the track, i.e. ε a / 2 =
//! 10.0 cm: the published number. That estimate treats the body as a free
//! particle driven by an acceleration k r. The stated tide on a circular
//! orbit has a twice-per-orbit term (3/2) k r, and the orbit responds as
//! Hill's variation does, which gives ε a = 20 cm radially and
//! (11/8) ε a = 28 cm along the track for a planet in the orbital plane
//! (two thirds of each averaged over directions). So the published value
//! is the earlier paper's order-of-magnitude estimate; the exact response
//! to the tide the paper states is 2 to 2.8 times larger, and that is what
//! [`integrate`] and the variational equations of [`crate::dynamics`] give.
//!
//! **"≈ 180 km over 10 years" (Section 3.6).** The paper describes a
//! trans-Neptunian object as "essentially in inertial motion" with a
//! deflection that grows "quadratically in time". Gomes et al. (2023)
//! Eq. (3) is exactly that, k r T² / 2 ≈ 500 m for 5 Earth masses at
//! 400 AU, 5.2 AU and 12 years, and it scales as d_T. At 800 AU, 42 AU and
//! 10 years it is 0.35 km (0.73 km on the axis toward the planet, where
//! the tide is 2 k r). Scaling the same 500 m as d_T⁴, the rule Section 3
//! gives for "a fixed number of orbits", gives 185 km. The published value
//! therefore follows from applying the fixed-number-of-orbits scaling to a
//! fixed-time drift; the paper's own description gives 0.35 to 0.73 km.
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

    /// Gomes et al. (2023) Eq. (3) evaluated, not rescaled: k r T² / 2 (m),
    /// half of the on-axis drift.
    pub fn envelope_drift_m(&self, r_au: f64, years: f64) -> f64 {
        0.5 * drift_m(self.tidal_acceleration_m_s2(r_au), years)
    }

    /// Gomes et al. (2023) Eq. (9) evaluated: ε a / 4 (m).
    pub fn envelope_quadrupole_m(&self, a_au: f64) -> f64 {
        0.25 * self.quadrupole_radial_m(a_au)
    }

    /// The planet's whole pull at the Sun, G M_X / d² (m/s²). Not
    /// observable from inside the solar system: everything falls together.
    pub fn direct_acceleration_m_s2(&self) -> f64 {
        self.gm() / self.distance_au.powi(2) * AU_M / (DAY_S * DAY_S)
    }
}

/// The order-of-magnitude estimates of Gomes et al. (2023), Section 2, for
/// 5 Earth masses at 400 AU acting on a body at 5.2 AU for 12 years. The
/// occultation paper's "≈ 180 km" and "≈ ±10 cm" are these numbers
/// rescaled (see [`rescaled`]).
pub mod envelope {
    /// Their Eq. (3): drift under a constant tidal acceleration,
    /// ε a_sun t² / 2 = k r t² / 2 (m). It grows as d_T at fixed time.
    pub const DRIFT_M: f64 = 500.0;
    /// Their Eq. (9): quadrupole oscillation, ε d_T / 4 (m): a free
    /// particle pushed at twice the orbital frequency by an acceleration
    /// k r. It grows as d_T⁴.
    pub const QUADRUPOLE_M: f64 = 6.0;
    /// Their Section 2.1.2: along-track epicycles are "typically twice as
    /// large (in meters) as the radial oscillations".
    pub const ALONG_OVER_RADIAL: f64 = 2.0;
    pub const MASS_EARTH: f64 = 5.0;
    pub const DISTANCE_AU: f64 = 400.0;
    pub const TARGET_AU: f64 = 5.2;
    pub const YEARS: f64 = 12.0;
}

/// An [`envelope`] number moved to another planet, target and duration:
/// `value × (M / 5)(400 / d)³ (a / 5.2)^a_power (T / 12)^t_power`.
pub fn rescaled(
    value_m: f64,
    planet: &PlanetX,
    a_au: f64,
    a_power: i32,
    years: f64,
    t_power: i32,
) -> f64 {
    value_m
        * (planet.mass_earth / envelope::MASS_EARTH)
        * (envelope::DISTANCE_AU / planet.distance_au).powi(3)
        * (a_au / envelope::TARGET_AU).powi(a_power)
        * (years / envelope::YEARS).powi(t_power)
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
