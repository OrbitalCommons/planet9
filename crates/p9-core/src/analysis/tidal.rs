//! Shared fixed-direction tidal quadrature from Iorio (2009),
//! arXiv:0907.4514, also used by the Iorio (2014) VP113 bounds.
//!
//! Secular eccentricity, inclination, perihelion and node rates in the field of a
//! distant, fixed point mass (paper Section 2, eqs 3-9, and Section 3).
//!
//! The perturbing acceleration is eq. (3),
//!
//! ```text
//!   A_X = -K r + 3 K (r . n_X) n_X ,     K = G M_X / r_X^3 ,
//! ```
//!
//! and the rates follow from the Gauss equations (6) and (7) averaged over one
//! orbital revolution with n_X held fixed. The paper did that average
//! symbolically and did not print the result ("extremely space-consuming");
//! here it is a quadrature over the mean anomaly, which for a smooth periodic
//! integrand converges to rounding error with a few hundred points.
//!
//! The added eccentricity/inclination rates also reproduce Iorio (2026),
//! arXiv:2602.00802, Eqs. (2)–(3), tested against their closed forms.
//!
//! Everything is per unit K, in days when K is in day^-2: the paper's
//! `F(a, e, I, Omega, omega; lambda_X, beta_X)` of eq. (8).

use crate::constants::{DAY_S, DEG2RAD, GM_SUN, PC_AU, RAD2DEG};
use crate::types::{elements_to_cartesian, OrbitalElements};
use crate::units::DAYS_PER_CENTURY;
use nalgebra::Vector3;

/// Number of mean-anomaly nodes in the orbit average.
const N_QUAD: usize = 720;

/// Milliarcseconds per radian.
const MAS_PER_RAD: f64 = PC_AU * 1.0e3;

/// Unit vector at longitude `lambda_deg`, latitude `beta_deg` in the chosen frame.
pub fn direction(lambda_deg: f64, beta_deg: f64) -> Vector3<f64> {
    let (l, b) = (lambda_deg * DEG2RAD, beta_deg * DEG2RAD);
    Vector3::new(b.cos() * l.cos(), b.cos() * l.sin(), b.sin())
}

/// Ecliptic longitude and latitude (degrees) of a direction; longitude in
/// [0, 360).
pub fn lon_lat_deg(n: &Vector3<f64>) -> (f64, f64) {
    let u = n.normalize();
    (
        (u.y.atan2(u.x) * RAD2DEG).rem_euclid(360.0),
        u.z.asin() * RAD2DEG,
    )
}

/// Orbit-averaged element rates per unit tidal parameter K.
#[derive(Debug, Clone, Copy)]
pub struct SecularRates {
    /// `<d e/dt> / K`, with eccentricity dimensionless (days).
    pub eccentricity: f64,
    /// `<d I/dt> / K`, inclination in radians (days).
    pub inclination: f64,
    /// `<d varpi/dt> / K`, eq. (6) averaged: the paper's F of eq. (8).
    pub varpi: f64,
    /// `<d Omega/dt> / K`, eq. (7) averaged.
    pub node: f64,
}

/// One orbit of a planet sampled uniformly in mean anomaly, with the
/// geometry the Gauss equations need at each sample. Building it once makes
/// a sky scan of [`OrbitSamples::rates_per_k`] cheap.
#[derive(Debug, Clone)]
pub struct OrbitSamples {
    /// Coefficient of the bracket in eq. (6): `eta / (n a e)`.
    varpi_coeff: f64,
    eccentricity_coeff: f64,
    inclination_coeff: f64,
    /// Coefficient of eq. (7): `1 / (n a sin I eta)`.
    node_coeff: f64,
    /// `2 sin^2(I/2)`, the node's share of the longitude of perihelion.
    dogleg: f64,
    samples: Vec<Sample>,
}

#[derive(Debug, Clone, Copy)]
struct Sample {
    pos: Vector3<f64>,
    r_hat: Vector3<f64>,
    t_hat: Vector3<f64>,
    h_hat: Vector3<f64>,
    cos_f: f64,
    sin_f: f64,
    eccentricity_lever: f64,
    inclination_lever: f64,
    /// `(1 + r/p) sin f`
    sin_f_lever: f64,
    /// `(r/a) sin(omega + f)`
    node_lever: f64,
}

impl OrbitSamples {
    pub fn new(orbit: &OrbitalElements) -> Self {
        let (a, e) = (orbit.a, orbit.e);
        let eta = (1.0 - e * e).sqrt();
        let n = orbit.mean_motion(GM_SUN);
        let p = orbit.semi_latus_rectum();

        let at = |mean_anomaly: f64| {
            elements_to_cartesian(
                &OrbitalElements {
                    mean_anomaly,
                    ..*orbit
                },
                GM_SUN,
            )
        };
        let peri = at(0.0);
        let p_hat = peri.pos.normalize();
        let h_hat = peri.pos.cross(&peri.vel).normalize();
        let q_hat = h_hat.cross(&p_hat);

        let samples = (0..N_QUAD)
            .map(|k| {
                let pos = at(std::f64::consts::TAU * k as f64 / N_QUAD as f64).pos;
                let r = pos.norm();
                let r_hat = pos / r;
                let (cos_f, sin_f) = (r_hat.dot(&p_hat), r_hat.dot(&q_hat));
                let sin_u = orbit.omega.sin() * cos_f + orbit.omega.cos() * sin_f;
                Sample {
                    pos,
                    r_hat,
                    t_hat: h_hat.cross(&r_hat),
                    h_hat,
                    cos_f,
                    sin_f,
                    eccentricity_lever: cos_f + (e + cos_f) / (1.0 + e * cos_f),
                    inclination_lever: (r / a)
                        * (orbit.omega.cos() * cos_f - orbit.omega.sin() * sin_f),
                    sin_f_lever: (1.0 + r / p) * sin_f,
                    node_lever: (r / a) * sin_u,
                }
            })
            .collect();
        Self {
            varpi_coeff: eta / (n * a * e),
            eccentricity_coeff: eta / (n * a),
            inclination_coeff: 1.0 / (n * a * eta),
            node_coeff: 1.0 / (n * a * orbit.i.sin() * eta),
            dogleg: 2.0 * (0.5 * orbit.i).sin().powi(2),
            samples,
        }
    }

    /// Average the Gauss equations (6) and (7) over the orbit for a
    /// perturber fixed in the direction `n_x` (unit vector in the same frame as the orbit).
    ///
    /// Returned rates are in rad/day per (day^-2) of K, i.e. in days.
    pub fn rates_per_k(&self, n_x: &Vector3<f64>) -> SecularRates {
        let (mut varpi, mut node) = (0.0, 0.0);
        let (mut eccentricity, mut inclination) = (0.0, 0.0);
        for s in &self.samples {
            // eq. (3) with K = 1
            let acc = -s.pos + 3.0 * s.pos.dot(n_x) * n_x;
            let (a_r, a_t, a_n) = (acc.dot(&s.r_hat), acc.dot(&s.t_hat), acc.dot(&s.h_hat));
            // eq. (7)
            let node_dot = self.node_coeff * a_n * s.node_lever;
            // eq. (6)
            varpi +=
                self.varpi_coeff * (-a_r * s.cos_f + a_t * s.sin_f_lever) + self.dogleg * node_dot;
            node += node_dot;
            // The other Gauss equations. Eccentricity is dimensionless;
            // inclination is in radians. No perturber-orbit average is taken.
            eccentricity += self.eccentricity_coeff * (a_r * s.sin_f + a_t * s.eccentricity_lever);
            inclination += self.inclination_coeff * a_n * s.inclination_lever;
        }
        let count = self.samples.len() as f64;
        SecularRates {
            eccentricity: eccentricity / count,
            inclination: inclination / count,
            varpi: varpi / count,
            node: node / count,
        }
    }
}

/// [`OrbitSamples::rates_per_k`] for a single direction.
pub fn secular_rates_per_k(orbit: &OrbitalElements, n_x: &Vector3<f64>) -> SecularRates {
    OrbitSamples::new(orbit).rates_per_k(n_x)
}

/// The paper's closed form for the node rate per unit K, eqs (64)-(67).
pub fn node_rate_per_k_eq64(orbit: &OrbitalElements, lambda_deg: f64, beta_deg: f64) -> f64 {
    let (e, inc, om) = (orbit.e, orbit.i, orbit.omega);
    let (l, b) = (lambda_deg * DEG2RAD, beta_deg * DEG2RAD);
    let dl = l - orbit.omega_big;
    let h = inc.cos() * b.sin() - inc.sin() * b.cos() * dl.sin();
    let g = inc.sin() * b.sin() + inc.cos() * b.cos() * dl.sin();
    let j = (-2.0 - 3.0 * e * e + 5.0 * e * e * (2.0 * om).cos()) * g
        - 5.0 * e * e * (2.0 * om).sin() * b.cos() * dl.cos();
    let n = orbit.mean_motion(GM_SUN);
    -3.0 / (4.0 * n * (1.0 - e * e).sqrt() * inc.sin()) * h * j
}

/// Tidal parameter K (s^-2) that produces the perihelion rate
/// `dvarpi_mas_per_cy` when the rate per unit K is `f_days`.
///
/// Negative when the tidal field of a positive mass in that direction drives
/// the perihelion the other way.
pub fn tidal_parameter(dvarpi_mas_per_cy: f64, f_days: f64) -> f64 {
    let rate_rad_per_day = dvarpi_mas_per_cy / MAS_PER_RAD / DAYS_PER_CENTURY;
    rate_rad_per_day / f_days / (DAY_S * DAY_S)
}

/// Heliocentric distance (AU) of a body of gravitational parameter `gm_x`
/// (AU^3/day^2) whose tidal parameter is `k_si` (s^-2): eq. (4) inverted.
pub fn distance_au(gm_x: f64, k_si: f64) -> f64 {
    (gm_x / (k_si * DAY_S * DAY_S)).cbrt()
}

/// Tidal parameter (s^-2) of a body of gravitational parameter `gm_x`
/// (AU^3/day^2) at `r_au`: eq. (4).
pub fn tidal_parameter_of(gm_x: f64, r_au: f64) -> f64 {
    gm_x / r_au.powi(3) / (DAY_S * DAY_S)
}

/// Where on the sky a stationary point of F sits, and F there.
#[derive(Debug, Clone, Copy)]
pub struct SkyPoint {
    pub lambda_deg: f64,
    pub beta_deg: f64,
    /// `<d varpi/dt> / K` in days.
    pub f_days: f64,
}

/// Global minimum and maximum of F over the sky, on a `step_deg` grid.
///
/// F is even under n_X -> -n_X, so each extremum occurs twice; the one
/// returned is whichever the grid meets first.
pub fn sky_extrema(orbit: &OrbitalElements, step_deg: f64) -> (SkyPoint, SkyPoint) {
    let n_lat = (180.0 / step_deg).round() as usize;
    let n_lon = (360.0 / step_deg).round() as usize;
    let mut lo: Option<SkyPoint> = None;
    let mut hi: Option<SkyPoint> = None;
    let samples = OrbitSamples::new(orbit);
    for jb in 0..=n_lat {
        let beta_deg = -90.0 + jb as f64 * step_deg;
        for jl in 0..n_lon {
            let lambda_deg = jl as f64 * step_deg;
            let f_days = samples.rates_per_k(&direction(lambda_deg, beta_deg)).varpi;
            let here = SkyPoint {
                lambda_deg,
                beta_deg,
                f_days,
            };
            if lo.is_none_or(|p| f_days < p.f_days) {
                lo = Some(here);
            }
            if hi.is_none_or(|p| f_days > p.f_days) {
                hi = Some(here);
            }
        }
    }
    (lo.unwrap(), hi.unwrap())
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    fn orbit(i_deg: f64) -> OrbitalElements {
        OrbitalElements {
            a: 9.5,
            e: 0.05,
            i: i_deg * DEG2RAD,
            omega_big: 0.0,
            omega: 30.0 * DEG2RAD,
            mean_anomaly: 0.0,
        }
    }

    /// For an in-plane perturber at angle phi from the perihelion the
    /// averaged quadrupole gives
    /// `<d varpi/dt> = -(3 K eta / 2 n) (2 - 5 cos^2 phi)`:
    /// retrograde across the apsidal line, prograde along it.
    #[test]
    fn in_plane_rate_matches_closed_form() {
        let o = orbit(1.0e-6);
        let n = o.mean_motion(GM_SUN);
        let eta = (1.0 - o.e * o.e).sqrt();
        for phi_deg in [0.0, 30.0, 50.77, 90.0, 140.0] {
            let lambda = 30.0 + phi_deg;
            let got = secular_rates_per_k(&o, &direction(lambda, 0.0)).varpi;
            let want = -1.5 * eta / n * (2.0 - 5.0 * (phi_deg * DEG2RAD).cos().powi(2));
            assert_relative_eq!(got, want, epsilon = 1e-6 * eta / n);
        }
    }

    /// A perturber on the orbit normal acts as a Hooke term -K r:
    /// `<d varpi/dt> = -(3/2) K eta / n`.
    #[test]
    fn polar_rate_matches_closed_form() {
        let o = orbit(1.0e-6);
        let n = o.mean_motion(GM_SUN);
        let eta = (1.0 - o.e * o.e).sqrt();
        let got = secular_rates_per_k(&o, &direction(0.0, 90.0)).varpi;
        assert_relative_eq!(got, -1.5 * eta / n, max_relative = 1e-6);
    }

    /// The paper's eq. (64) for the node agrees with the quadrature of
    /// eq. (7) for an inclined orbit and a generic direction.
    #[test]
    fn node_rate_matches_eq64() {
        let o = orbit(20.0);
        for (l, b) in [(10.0, 5.0), (200.0, -40.0), (300.0, 70.0)] {
            let got = secular_rates_per_k(&o, &direction(l, b)).node;
            let want = node_rate_per_k_eq64(&o, l, b);
            assert_relative_eq!(got, want, max_relative = 1e-9);
        }
    }

    #[test]
    fn distance_inverts_tidal_parameter() {
        let k = tidal_parameter_of(GM_SUN * 3.0e-6, 150.0);
        assert_relative_eq!(distance_au(GM_SUN * 3.0e-6, k), 150.0, max_relative = 1e-12);
    }
    /// Independent closed forms: Iorio (2026), arXiv:2602.00802, Eqs. 2–3.
    /// Compare them with the numerical Gauss average in several orientations.
    #[test]
    fn eccentricity_and_inclination_match_analytic_fixed_tide() {
        for (inc, ecc) in [(20.0, 0.05), (60.0, 0.3), (120.0, 0.7)] {
            let o = OrbitalElements {
                e: ecc,
                omega_big: 47.0 * DEG2RAD,
                ..orbit(inc)
            };
            let n = o.mean_motion(GM_SUN);
            let eta = (1.0 - o.e * o.e).sqrt();
            let om = o.omega_big;
            let l = Vector3::new(om.cos(), om.sin(), 0.0);
            let m = Vector3::new(-o.i.cos() * om.sin(), o.i.cos() * om.cos(), o.i.sin());
            let h = l.cross(&m);
            for (lon, lat) in [(10.0, 5.0), (200.0, -40.0), (300.0, 70.0)] {
                let d = direction(lon, lat);
                let (rl, rm, rh) = (d.dot(&l), d.dot(&m), d.dot(&h));
                let (s2, c2) = (2.0 * o.omega).sin_cos();
                let want_e =
                    15.0 * o.e * eta / (4.0 * n) * (-2.0 * rl * rm * c2 + (rl * rl - rm * rm) * s2);
                let want_i = 3.0 * rh / (4.0 * n * eta)
                    * ((2.0 + 3.0 * o.e * o.e) * rl + 5.0 * o.e * o.e * (rl * c2 + rm * s2));
                let got = secular_rates_per_k(&o, &d);
                assert_relative_eq!(
                    got.eccentricity,
                    want_e,
                    max_relative = 1e-9,
                    epsilon = 1e-8
                );
                assert_relative_eq!(got.inclination, want_i, max_relative = 1e-9, epsilon = 1e-8);
            }
        }
    }
}
