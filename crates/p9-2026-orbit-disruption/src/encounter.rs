//! One stellar flyby: its geometry, and a star-only reference integration.
//!
//! The star moves on the exact Sun–star hyperbola (asymptotic speed v∞,
//! impact parameter b). [`Encounter`] holds that geometry for both
//! integrations in this crate:
//!
//! * [`crate::system::integrate_window`] — the paper's model: Sun, the four
//!   giant planets and a massive P9 stepped with p9-core's Wisdom–Holman
//!   map while the star passes.
//! * [`integrate_flyby`] (here) — P9 as a test particle under Sun + star
//!   only, with an adaptive Dormand–Prince 5(4) scheme. It plays the part of
//!   the paper's Bulirsch–Stoer reruns (Section 3.2, Fig. 4): an independent
//!   method to check the fixed-step map against, and a cheap one for
//!   scanning the unpublished geometry of the Table 1 encounters.

use nalgebra::{Matrix3, Vector3};
use p9_core::constants::{AU_M, DAY_S, GM_SUN, KMS_TO_AUDAY};
use p9_core::types::{cartesian_to_elements, OrbitalElements, StateVector};
use rand::Rng;
use std::f64::consts::PI;

/// A hyperbolic Sun–star encounter.
#[derive(Debug, Clone, Copy)]
pub struct Encounter {
    /// Stellar mass (M☉).
    pub mass_solar: f64,
    /// Relative speed at infinity (km/s).
    pub v_inf_kms: f64,
    /// Impact parameter (AU).
    pub b_au: f64,
    /// Unit vector of the incoming asymptotic velocity.
    pub s_hat: Vector3<f64>,
    /// Unit vector from the Sun to the point of closest approach of the
    /// undeflected straight line (perpendicular to `s_hat`).
    pub b_hat: Vector3<f64>,
}

/// Uniform unit vector on the sphere.
pub fn random_unit<R: Rng>(rng: &mut R) -> Vector3<f64> {
    let z: f64 = rng.gen_range(-1.0..1.0);
    let phi: f64 = rng.gen_range(0.0..2.0 * PI);
    let s = (1.0 - z * z).sqrt();
    Vector3::new(s * phi.cos(), s * phi.sin(), z)
}

impl Encounter {
    /// Isotropic orientation with the given mass, speed and impact parameter.
    pub fn random_orientation<R: Rng>(
        rng: &mut R,
        mass_solar: f64,
        v_inf_kms: f64,
        b_au: f64,
    ) -> Self {
        let s_hat = random_unit(rng);
        Self::about_direction(rng, mass_solar, v_inf_kms, b_au, s_hat)
    }

    /// Random azimuths with the incoming velocity at angle `theta_deg` to
    /// the ecliptic, θ = arcsin(v_z / v) as in Table 1.
    pub fn with_ecliptic_angle<R: Rng>(
        rng: &mut R,
        mass_solar: f64,
        v_inf_kms: f64,
        b_au: f64,
        theta_deg: f64,
    ) -> Self {
        let (sin_t, cos_t) = theta_deg.to_radians().sin_cos();
        let az: f64 = rng.gen_range(0.0..2.0 * PI);
        let s_hat = Vector3::new(cos_t * az.cos(), cos_t * az.sin(), sin_t);
        Self::about_direction(rng, mass_solar, v_inf_kms, b_au, s_hat)
    }

    /// Given incoming direction, random azimuth of the impact vector.
    pub fn about_direction<R: Rng>(
        rng: &mut R,
        mass_solar: f64,
        v_inf_kms: f64,
        b_au: f64,
        s_hat: Vector3<f64>,
    ) -> Self {
        let helper = if s_hat.x.abs() < 0.9 {
            Vector3::x()
        } else {
            Vector3::y()
        };
        let e1 = s_hat.cross(&helper).normalize();
        let e2 = s_hat.cross(&e1);
        let phi: f64 = rng.gen_range(0.0..2.0 * PI);
        Self {
            mass_solar,
            v_inf_kms,
            b_au,
            s_hat,
            b_hat: e1 * phi.cos() + e2 * phi.sin(),
        }
    }

    /// Angle between the incoming velocity and the ecliptic (deg), Table 1's θ.
    pub fn theta_deg(&self) -> f64 {
        self.s_hat.z.clamp(-1.0, 1.0).asin().to_degrees()
    }

    /// Table 1's impulse J = 2Gm/(vb) (m/s).
    pub fn impulse_ms(&self) -> f64 {
        let gm_si = GM_SUN * AU_M.powi(3) / (DAY_S * DAY_S);
        2.0 * gm_si * self.mass_solar / (self.v_inf_kms * 1e3 * self.b_au * AU_M)
    }

    /// G(M☉ + m) in AU³/day².
    pub fn mu(&self) -> f64 {
        GM_SUN * (1.0 + self.mass_solar)
    }

    /// Eccentricity and semi-latus rectum of the relative hyperbola.
    fn conic(&self) -> (f64, f64) {
        let v = self.v_inf_kms * KMS_TO_AUDAY;
        let a_h = self.mu() / (v * v);
        let e = (1.0 + (self.b_au / a_h).powi(2)).sqrt();
        (e, a_h * (e * e - 1.0))
    }

    /// Closest Sun–star distance (AU).
    pub fn periastron_au(&self) -> f64 {
        let (e, p) = self.conic();
        p / (1.0 + e)
    }

    /// Star state relative to the Sun on the incoming leg at distance `d_au`.
    pub fn incoming_state(&self, d_au: f64) -> StateVector {
        let (e, p) = self.conic();
        let mu = self.mu();
        let cos_nu = ((p / d_au - 1.0) / e).clamp(-1.0, 1.0);
        let nu = -cos_nu.acos();
        let pos = Vector3::new(d_au * nu.cos(), d_au * nu.sin(), 0.0);
        let k = (mu / p).sqrt();
        let vel = Vector3::new(-k * nu.sin(), k * (e + nu.cos()), 0.0);
        // Incoming asymptote direction in the perifocal frame.
        let sin_inf = (1.0 - 1.0 / (e * e)).sqrt();
        let u_in = Vector3::new(sin_inf, e - 1.0 / e, 0.0).normalize();
        let z = Vector3::z();
        let h_hat = self.b_hat.cross(&self.s_hat);
        let world = Matrix3::from_columns(&[self.s_hat, h_hat.cross(&self.s_hat), h_hat]);
        let peri = Matrix3::from_columns(&[u_in, z.cross(&u_in), z]);
        let rot = world * peri.transpose();
        StateVector::new(rot * pos, rot * vel)
    }
}

/// Result of one flyby.
#[derive(Debug, Clone, Copy)]
pub struct FlybyResult {
    pub before: OrbitalElements,
    /// `None` if P9 left the encounter unbound from the Sun.
    pub after: Option<OrbitalElements>,
    /// Closest star–P9 distance (AU).
    pub d9_min_au: f64,
}

type State = [f64; 12];

fn deriv(y: &State, gm_star: f64, mu_rel: f64) -> State {
    let r = Vector3::new(y[0], y[1], y[2]);
    let rs = Vector3::new(y[6], y[7], y[8]);
    let d = r - rs;
    let a9 =
        -GM_SUN * r / r.norm().powi(3) - gm_star * (d / d.norm().powi(3) + rs / rs.norm().powi(3));
    let a_s = -mu_rel * rs / rs.norm().powi(3);
    [
        y[3], y[4], y[5], a9.x, a9.y, a9.z, y[9], y[10], y[11], a_s.x, a_s.y, a_s.z,
    ]
}

fn axpy(y: &State, h: f64, terms: &[(f64, &State)]) -> State {
    let mut out = *y;
    for (c, k) in terms {
        for i in 0..12 {
            out[i] += h * c * k[i];
        }
    }
    out
}

/// Integrate P9 (heliocentric `p9`) through `enc`, starting and ending with
/// the star at `d_au` from the Sun.
pub fn integrate_flyby(enc: &Encounter, p9: StateVector, d_au: f64, rel_tol: f64) -> FlybyResult {
    let before = cartesian_to_elements(&p9, GM_SUN);
    let star = enc.incoming_state(d_au);
    let gm_star = GM_SUN * enc.mass_solar;
    let mu_rel = enc.mu();
    let mut y: State = [
        p9.pos.x, p9.pos.y, p9.pos.z, p9.vel.x, p9.vel.y, p9.vel.z, star.pos.x, star.pos.y,
        star.pos.z, star.vel.x, star.vel.y, star.vel.z,
    ];
    let f = |y: &State| deriv(y, gm_star, mu_rel);

    // Dormand–Prince 5(4) tableau.
    const C: [[f64; 6]; 6] = [
        [1.0 / 5.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        [3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0],
        [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0],
        [
            19372.0 / 6561.0,
            -25360.0 / 2187.0,
            64448.0 / 6561.0,
            -212.0 / 729.0,
            0.0,
            0.0,
        ],
        [
            9017.0 / 3168.0,
            -355.0 / 33.0,
            46732.0 / 5247.0,
            49.0 / 176.0,
            -5103.0 / 18656.0,
            0.0,
        ],
        [
            35.0 / 384.0,
            0.0,
            500.0 / 1113.0,
            125.0 / 192.0,
            -2187.0 / 6784.0,
            11.0 / 84.0,
        ],
    ];
    const E: [f64; 7] = [
        71.0 / 57600.0,
        0.0,
        -71.0 / 16695.0,
        71.0 / 1920.0,
        -17253.0 / 339200.0,
        22.0 / 525.0,
        -1.0 / 40.0,
    ];

    let mut h = 1.0e3;
    let mut d9_min = f64::INFINITY;
    let mut k1 = f(&y);
    loop {
        let k2 = f(&axpy(&y, h, &[(C[0][0], &k1)]));
        let k3 = f(&axpy(&y, h, &[(C[1][0], &k1), (C[1][1], &k2)]));
        let k4 = f(&axpy(
            &y,
            h,
            &[(C[2][0], &k1), (C[2][1], &k2), (C[2][2], &k3)],
        ));
        let k5 = f(&axpy(
            &y,
            h,
            &[
                (C[3][0], &k1),
                (C[3][1], &k2),
                (C[3][2], &k3),
                (C[3][3], &k4),
            ],
        ));
        let k6 = f(&axpy(
            &y,
            h,
            &[
                (C[4][0], &k1),
                (C[4][1], &k2),
                (C[4][2], &k3),
                (C[4][3], &k4),
                (C[4][4], &k5),
            ],
        ));
        let y_new = axpy(
            &y,
            h,
            &[
                (C[5][0], &k1),
                (C[5][2], &k3),
                (C[5][3], &k4),
                (C[5][4], &k5),
                (C[5][5], &k6),
            ],
        );
        let k7 = f(&y_new);
        // Error norm: positions scaled by the P9 and star distances,
        // velocities by their speeds.
        let scale = |i: usize| -> f64 {
            let base = (i / 3) * 3;
            let n = (y[base].powi(2) + y[base + 1].powi(2) + y[base + 2].powi(2)).sqrt();
            rel_tol * n.max(1e-12)
        };
        let mut err: f64 = 0.0;
        for i in 0..12 {
            let e = h
                * (E[0] * k1[i]
                    + E[2] * k3[i]
                    + E[3] * k4[i]
                    + E[4] * k5[i]
                    + E[5] * k6[i]
                    + E[6] * k7[i]);
            err = err.max((e / scale(i)).abs());
        }
        if err <= 1.0 {
            y = y_new;
            k1 = k7;
            let d = ((y[0] - y[6]).powi(2) + (y[1] - y[7]).powi(2) + (y[2] - y[8]).powi(2)).sqrt();
            d9_min = d9_min.min(d);
            let rs2 = y[6] * y[6] + y[7] * y[7] + y[8] * y[8];
            let rdotv = y[6] * y[9] + y[7] * y[10] + y[8] * y[11];
            if rdotv > 0.0 && rs2 >= d_au * d_au {
                break;
            }
        }
        let fac = if err == 0.0 {
            5.0
        } else {
            (0.9 * err.powf(-0.2)).clamp(0.2, 5.0)
        };
        h *= fac;
    }
    let p9_after = StateVector::new(
        Vector3::new(y[0], y[1], y[2]),
        Vector3::new(y[3], y[4], y[5]),
    );
    let el = cartesian_to_elements(&p9_after, GM_SUN);
    FlybyResult {
        before,
        after: (el.e < 1.0 && el.a > 0.0).then_some(el),
        d9_min_au: d9_min,
    }
}

/// The paper's combined orbit-shift metric (Appendix G):
/// δ = |Δa| + a|Δe| + a|ΔI| (ΔI in radians), with a the pre-encounter
/// semimajor axis.
pub fn delta_metric(before: &OrbitalElements, after: &OrbitalElements) -> f64 {
    (after.a - before.a).abs()
        + before.a * (after.e - before.e).abs()
        + before.a * (after.i - before.i).abs()
}
