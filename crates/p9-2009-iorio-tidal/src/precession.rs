//! Orbit-averaged perihelion precession under the tidal field of a fixed body.

use nalgebra::{Matrix3, Vector3};
use p9_core::constants::{GM_SUN, TWO_PI};
use p9_core::types::{elements_to_cartesian, OrbitalElements};

/// Samples per revolution, uniform in mean anomaly. The integrand is smooth
/// and periodic, so the average converges exponentially.
const SAMPLES: usize = 512;

/// Averaged response of one orbit to the acceleration of eq. (5).
///
/// Gauss' equation (18) is linear in the perturbing acceleration, so the rate
/// is `A . g` for a vector `g` that depends only on the position in the orbit.
/// Averaging with `A = -K r + 3 K (r . n) n` leaves
/// `K (hooke + n^T tensor n)`, which holds for every direction `n` of X.
#[derive(Debug, Clone, Copy)]
pub struct PerihelionResponse {
    /// Rate per unit K from the isotropic term, days (eq. 20).
    pub hooke: f64,
    /// Rate per unit K from the term along `n`, days, as a quadratic form.
    pub tensor: Matrix3<f64>,
}

impl PerihelionResponse {
    pub fn new(orbit: &OrbitalElements) -> Self {
        let n = orbit.mean_motion(GM_SUN);
        let (a, e) = (orbit.a, orbit.e);
        let s = (1.0 - e * e).sqrt();
        let p = orbit.semi_latus_rectum();
        let sin_i = orbit.i.sin();
        let node_weight = 2.0 * (orbit.i / 2.0).sin().powi(2) / (n * a * a * sin_i * s);

        let at = |mean_anomaly: f64| {
            let sample = OrbitalElements {
                mean_anomaly,
                ..*orbit
            };
            elements_to_cartesian(&sample, GM_SUN)
        };
        let perihelion = at(0.0).pos.normalize();

        let mut hooke = 0.0;
        let mut outer = Matrix3::zeros();
        for k in 0..SAMPLES {
            let state = at(TWO_PI * k as f64 / SAMPLES as f64);
            let r = state.pos.norm();
            let radial = state.pos / r;
            let normal = state.pos.cross(&state.vel).normalize();
            let transverse = normal.cross(&radial);
            let cos_f = radial.dot(&perihelion);
            let sin_f = radial.dot(&normal.cross(&perihelion));
            let sin_u = radial.z / sin_i;

            let g: Vector3<f64> = (radial * -cos_f + transverse * ((1.0 + r / p) * sin_f))
                * (s / (n * a * e))
                + normal * (node_weight * r * sin_u);
            hooke -= state.pos.dot(&g);
            outer += state.pos * g.transpose() * 3.0;
        }
        let outer = outer / SAMPLES as f64;
        Self {
            hooke: hooke / SAMPLES as f64,
            tensor: (outer + outer.transpose()) * 0.5,
        }
    }

    /// Precession rate per unit K (days) for X in the unit direction `n_x`.
    pub fn coefficient(&self, n_x: &Vector3<f64>) -> f64 {
        self.hooke + n_x.dot(&(self.tensor * n_x))
    }
}

/// Unit vector towards ecliptic longitude and latitude in radians (eqs. 25-27).
pub fn direction(lon: f64, lat: f64) -> Vector3<f64> {
    Vector3::new(lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin())
}
