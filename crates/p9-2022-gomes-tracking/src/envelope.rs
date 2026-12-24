//! Section 2, "The back of the envelope": sizes of the displacements a
//! distant point mass raises on a tracked body, eqs (2)-(10).
//!
//! A tracer at heliocentric distance `d_t` on a near-circular orbit of
//! angular frequency `Omega_0` feels a tidal acceleration that is a fraction
//! `epsilon` of the Sun's pull (eq. 2). Everything else is `epsilon` times a
//! length or an angle.

use p9_core::constants::{AU_M, EARTH_MASS_SOLAR, PC_AU, TWO_PI};

/// Microarcseconds per radian.
pub const UAS_PER_RAD: f64 = PC_AU * 1.0e6;

/// A perturber and the body it perturbs.
#[derive(Debug, Clone, Copy)]
pub struct Setup {
    /// Mass of Planet X, Earth masses.
    pub m_x_earth: f64,
    /// Heliocentric distance of Planet X, AU.
    pub d_x_au: f64,
    /// Heliocentric distance of the tracer, AU.
    pub d_t_au: f64,
}

impl Setup {
    /// The paper's nominal case: 5 M_earth at 400 AU acting on a body at
    /// Jupiter's 5.2 AU.
    pub fn nominal() -> Self {
        Self {
            m_x_earth: 5.0,
            d_x_au: 400.0,
            d_t_au: 5.2,
        }
    }

    /// Eq. (2): tidal over solar acceleration,
    /// `epsilon = (M_X / M_sun) (d_T / d_X)^3`.
    pub fn epsilon(&self) -> f64 {
        self.m_x_earth * EARTH_MASS_SOLAR * (self.d_t_au / self.d_x_au).powi(3)
    }

    /// Orbital period of the tracer, years (Kepler's third law).
    pub fn period_years(&self) -> f64 {
        self.d_t_au.powf(1.5)
    }

    /// Orbital phase `Omega_0 t` swept in `t_years`, radians.
    fn phase(&self, t_years: f64) -> f64 {
        TWO_PI * t_years / self.period_years()
    }

    /// Eq. (3): displacement under a constant tidal acceleration,
    /// `(1/2) epsilon a_sun t^2`, metres. With `a_sun = Omega_0^2 d_T` this
    /// is `(1/2) epsilon (Omega_0 t)^2 d_T`.
    pub fn constant_acceleration_shift_m(&self, t_years: f64) -> f64 {
        0.5 * self.epsilon() * self.phase(t_years).powi(2) * self.d_t_au * AU_M
    }

    /// Eq. (4): the same as an angle seen from the barycentre,
    /// microarcseconds.
    pub fn constant_acceleration_shift_uas(&self, t_years: f64) -> f64 {
        0.5 * self.epsilon() * self.phase(t_years).powi(2) * UAS_PER_RAD
    }

    /// Eq. (5): radial offset at fixed period for a polar Planet X,
    /// `epsilon d_T / 3`, metres.
    pub fn radial_shift_m(&self) -> f64 {
        self.epsilon() * self.d_t_au * AU_M / 3.0
    }

    /// Eq. (6): angular lag from the period change `epsilon P / 2` at fixed
    /// semi-major axis, `2 pi epsilon t / (2 P)`, microarcseconds.
    pub fn period_lag_uas(&self, t_years: f64) -> f64 {
        0.5 * self.epsilon() * self.phase(t_years) * UAS_PER_RAD
    }

    /// Eq. (7): precession angle `epsilon Omega_0 t`, microarcseconds. The
    /// nodal signal is this times `sin i`, the apsidal one times `2 e`.
    pub fn precession_uas(&self, t_years: f64) -> f64 {
        self.epsilon() * self.phase(t_years) * UAS_PER_RAD
    }

    /// Eq. (8): radial signal of apsidal precession per unit eccentricity,
    /// `epsilon Omega_0 t d_T`, metres.
    pub fn apsidal_range_m(&self, t_years: f64) -> f64 {
        self.epsilon() * self.phase(t_years) * self.d_t_au * AU_M
    }

    /// Eq. (9): amplitude of the forced quadrupole oscillation,
    /// `epsilon d_T / 4`, metres.
    pub fn quadrupole_m(&self) -> f64 {
        0.25 * self.epsilon() * self.d_t_au * AU_M
    }

    /// Eq. (10): the same as an angle, `epsilon / 4`, microarcseconds.
    pub fn quadrupole_uas(&self) -> f64 {
        0.25 * self.epsilon() * UAS_PER_RAD
    }
}

/// Mass uncertainty at distance `d_au` equivalent to `sigma_at_400` at the
/// paper's reference 400 AU: every tidal effect goes as `M_X / d_X^3`.
pub fn sigma_at_distance(sigma_at_400: f64, d_au: f64) -> f64 {
    sigma_at_400 * (d_au / 400.0).powi(3)
}

/// Largest distance (AU) at which a body of `mass_earth` is an
/// `n_sigma` detection, given the uncertainty `sigma_at_400` (Earth masses)
/// at 400 AU.
pub fn detection_distance_au(mass_earth: f64, n_sigma: f64, sigma_at_400: f64) -> f64 {
    400.0 * (mass_earth / (n_sigma * sigma_at_400)).cbrt()
}

/// Uncertainty at 400 AU (Earth masses) needed to detect `mass_earth` at
/// `d_au` with `n_sigma` significance.
pub fn sigma_needed_at_400(mass_earth: f64, d_au: f64, n_sigma: f64) -> f64 {
    mass_earth / n_sigma * (400.0 / d_au).powi(3)
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    fn detection_distance_inverts_sigma_needed() {
        let s = sigma_needed_at_400(5.0, 800.0, 5.0);
        assert_relative_eq!(
            detection_distance_au(5.0, 5.0, s),
            800.0,
            max_relative = 1e-12
        );
        assert_relative_eq!(sigma_at_distance(s, 800.0), 1.0, max_relative = 1e-12);
    }

    #[test]
    fn epsilon_scales_as_the_cube_of_the_tracer_distance() {
        let jup = Setup::nominal();
        let sat = Setup {
            d_t_au: 10.4,
            ..jup
        };
        assert_relative_eq!(sat.epsilon() / jup.epsilon(), 8.0, max_relative = 1e-12);
    }
}
