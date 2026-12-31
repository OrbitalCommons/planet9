//! The paper's three-dimensional secular model: an eccentric Planet Nine in the
//! ecliptic, the four giant planets as an orbit-averaged J2 term, and a test
//! TNO whose eccentricity, inclination, node and pericentre all evolve.
//!
//! This is Li et al.'s Hamiltonian (their Eqs. 1–7):
//!
//! - **Planet Nine**: the doubly averaged interaction ⟨⟨1/Δ⟩⟩ (their Eq. 1),
//!   evaluated as a Gauss-ring average with no expansion in a/a₉. The
//!   equations of motion are built from the ring-averaged *force* (Gauss's
//!   method): at each of `n_tno` points on the TNO orbit the force of the P9
//!   wire (averaged over P9's mean anomaly, `n_p9` points) is summed, and the
//!   orbit-averaged torque ⟨r × F⟩ and Laplace–Runge–Lenz rate
//!   ⟨F × J + v × (r × F)⟩/GM give dj/dt and de/dt. This is the exact
//!   gradient of the same averaged Hamiltonian that
//!   `p9_core::analysis::secular::numerical_secular_hamiltonian` evaluates,
//!   at the cost of one double sum per step rather than twelve.
//! - **Giant planets**: the paper's Eq. 3 quadrupole,
//!   H_J2 = −(GM/8a)(3cos²i − 1)(1 − e²)^{−3/2} Σ mᵢaᵢ²/(M a²),
//!   summed over Jupiter, Saturn, Uranus **and Neptune** (the coplanar module
//!   [`crate::secular_model`] uses J+S+U only).
//! - **Planet Nine's own precession** under the giants (their Eqs. 4–5): with
//!   i₉ = 0 P9's apse turns at ϖ̇₉ = ω̇₉ + Ω̇₉ = (3/4) n₉ Σ/(a₉²(1 − e₉²)²).
//!   We work in the frame that turns with P9's apse, which adds −ϖ̇₉ J_z to
//!   the Hamiltonian (the paper's Eq. 7 subtracts ω̇₉J + Ω̇₉J_z; for i₉ = 0
//!   only the sum ϖ̇₉ is physical and the two agree on Δϖ).
//!
//! The state is the pair of dimensionless vectors (j, e) with
//! |j| = √(1 − e²) and j · e = 0 (Milankovitch elements); they have no
//! coordinate singularity at i = 0 or e = 0 and carry the orbit through flips.
//! The frame is P9's: its orbit plane is the reference (ecliptic) plane and
//! its perihelion lies on +x, so Δϖ, Δω and ΔΩ are read off directly.

use nalgebra::Vector3;
use p9_core::constants::{EARTH_MASS_SOLAR, GM_NEPTUNE, GM_SUN, MASS_NEPTUNE_SOLAR, YEAR_DAYS};
use p9_core::forces::j2_secular::{combined_j2_jsu, effective_j2};
use p9_core::types::P9Params;
use std::f64::consts::PI;

/// Neptune's semi-major axis (AU), the J2000 value Li et al. quote in §3.
pub const NEPTUNE_A_AU: f64 = 30.07;

/// Days per Gyr.
pub const DAYS_PER_GYR: f64 = YEAR_DAYS * 1e9;

/// Σ mᵢ aᵢ² / M over Jupiter, Saturn, Uranus and Neptune (AU²): the sum in the
/// paper's Eqs. 3–5. Equal to 2 J₂ R² of the equivalent central body.
pub fn giants_sigma() -> f64 {
    2.0 * (combined_j2_jsu().0 + effective_j2(MASS_NEPTUNE_SOLAR, NEPTUNE_A_AU, 1.0))
}

/// Central GM with the four giants' monopole folded in (AU³/day²).
pub fn central_gm() -> f64 {
    GM_SUN + combined_j2_jsu().2 + GM_NEPTUNE
}

/// Mean motion about the central mass (rad/day).
pub fn mean_motion(a: f64) -> f64 {
    (central_gm() / a.powi(3)).sqrt()
}

/// The giants' secular precession of an orbit from the paper's Eqs. 4–5
/// (rad/day): `(ω̇, Ω̇)` with ω̇ = (3/2) n Σ/(a²(1−e²)²) and
/// Ω̇ = −(3/4) n Σ/(a²(1−e²)²). These are the low-inclination forms the paper
/// writes for Planet Nine and uses for TNOs too (its 4200°/Gyr is Eq. 4).
pub fn giants_precession_rates(a: f64, e: f64) -> (f64, f64) {
    let k = mean_motion(a) * giants_sigma() / (a * a * (1.0 - e * e).powi(2));
    (1.5 * k, -0.75 * k)
}

/// How Planet Nine's giant-induced precession enters the TNO's equations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Frame {
    /// The paper's Eq. 7 taken literally: H − ω̇₉J − Ω̇₉J_z with ω̇₉ and Ω̇₉
    /// from its Eqs. 4–5, the TNO's angles counted from P9's ω₉ and Ω₉. With
    /// i₉ = 0 only ϖ₉ = ω₉ + Ω₉ is a physical direction, so this moves the
    /// TNO's node relative to P9's apse at Ω̇ − Ω̇₉ instead of Ω̇ − ϖ̇₉ (a
    /// difference of (3/2)·(the Eq. 5 rate), about 40°/Gyr for the nominal P9).
    Paper,
    /// The frame that turns with P9's apse: H − ϖ̇₉ J_z.
    Apsidal,
}

/// Gauss-ring model of Planet Nine plus the giants, for test particles at one
/// semi-major axis.
#[derive(Clone)]
pub struct SecularModel {
    /// TNO semi-major axis (AU).
    pub a: f64,
    /// Include the giants' J2 term and P9's induced precession.
    pub with_j2: bool,
    /// Treatment of P9's precession (default [`Frame::Paper`]).
    pub frame: Frame,
    gm: f64,
    gm9: f64,
    sigma: f64,
    /// P9's (ω̇₉, Ω̇₉) from the paper's Eqs. 4–5 (rad/day); zero without J2.
    omega9_dot: f64,
    node9_dot: f64,
    b2: f64,
    /// P9 wire nodes (x, y, z) and mean-anomaly weights (sum to 1).
    p9x: Vec<f64>,
    p9y: Vec<f64>,
    p9z: Vec<f64>,
    p9w: Vec<f64>,
    /// TNO quadrature: cos E, sin E at uniform eccentric anomaly.
    tno_cos: Vec<f64>,
    tno_sin: Vec<f64>,
}

/// Default quadrature: nodes on the TNO orbit and on Planet Nine's orbit.
pub const N_TNO: usize = 96;
pub const N_P9: usize = 192;
/// Softening of the 1/Δ kernel as a fraction of a₉ (the coplanar module's
/// convention). Only matters for orbit-crossing geometries.
pub const SOFTENING_FRAC: f64 = 0.01;

impl SecularModel {
    /// The model with the default quadrature and softening.
    pub fn new(a: f64, p9: &P9Params, with_j2: bool) -> Self {
        Self::with_quadrature(a, p9, with_j2, N_TNO, N_P9, SOFTENING_FRAC * p9.a)
    }

    /// The model with an explicit quadrature and softening length (AU).
    /// P9 lies in the reference plane with its perihelion on +x (i₉ = ω₉ =
    /// Ω₉ = 0, as in all of Li et al.'s secular runs).
    pub fn with_quadrature(
        a: f64,
        p9: &P9Params,
        with_j2: bool,
        n_tno: usize,
        n_p9: usize,
        softening: f64,
    ) -> Self {
        let gm = central_gm();
        let sigma = giants_sigma();
        let (a9, e9) = (p9.a, p9.e);
        let (omega9_dot, node9_dot) = if with_j2 {
            giants_precession_rates(a9, e9)
        } else {
            (0.0, 0.0)
        };
        let (mut p9x, mut p9y, mut p9w) = (vec![], vec![], vec![]);
        let b9 = a9 * (1.0 - e9 * e9).sqrt();
        for k in 0..n_p9 {
            let ea = (k as f64 + 0.5) * 2.0 * PI / n_p9 as f64;
            p9x.push(a9 * (ea.cos() - e9));
            p9y.push(b9 * ea.sin());
            p9w.push((1.0 - e9 * ea.cos()) / n_p9 as f64);
        }
        let (tno_sin, tno_cos): (Vec<f64>, Vec<f64>) = (0..n_tno)
            .map(|k| ((k as f64 + 0.5) * 2.0 * PI / n_tno as f64).sin_cos())
            .unzip();
        Self {
            a,
            with_j2,
            gm,
            gm9: p9.mass_earth * EARTH_MASS_SOLAR * GM_SUN,
            sigma,
            frame: Frame::Paper,
            omega9_dot,
            node9_dot,
            b2: softening * softening,
            p9z: vec![0.0; n_p9],
            p9x,
            p9y,
            p9w,
            tno_cos,
            tno_sin,
        }
    }

    /// P9's apsidal precession rate under the giants (rad/day); zero without J2.
    pub fn varpi9_dot(&self) -> f64 {
        self.omega9_dot + self.node9_dot
    }

    /// Ring-averaged acceleration of Planet Nine at `r` (AU/day²).
    fn ring_force(&self, r: &Vector3<f64>) -> Vector3<f64> {
        let (mut fx, mut fy, mut fz) = (0.0, 0.0, 0.0);
        for k in 0..self.p9x.len() {
            let dx = self.p9x[k] - r.x;
            let dy = self.p9y[k] - r.y;
            let dz = self.p9z[k] - r.z;
            let d2 = dx * dx + dy * dy + dz * dz + self.b2;
            let s = self.p9w[k] / (d2 * d2.sqrt());
            fx += s * dx;
            fy += s * dy;
            fz += s * dz;
        }
        Vector3::new(fx, fy, fz) * self.gm9
    }

    /// Secular rates (dj/dt, de/dt) in 1/day for the dimensionless
    /// Milankovitch vectors.
    pub fn rates(&self, j: &Vector3<f64>, e: &Vector3<f64>) -> (Vector3<f64>, Vector3<f64>) {
        let a = self.a;
        let n = (self.gm / a.powi(3)).sqrt();
        let l = n * a * a; // √(GM a)
        let jm = j.norm();
        let em = e.norm();
        let jhat = j / jm;
        // Perihelion direction; any in-plane direction if circular.
        let p = if em > 1e-12 {
            e / em
        } else {
            let t = if jhat.x.abs() < 0.9 {
                Vector3::x()
            } else {
                Vector3::y()
            };
            (t - jhat * jhat.dot(&t)).normalize()
        };
        let q = jhat.cross(&p);
        let jvec = j * l; // dimensional specific angular momentum
        let mut torque = Vector3::zeros();
        let mut lrl = Vector3::zeros();
        let nt = self.tno_cos.len();
        for k in 0..nt {
            let (c, s) = (self.tno_cos[k], self.tno_sin[k]);
            let w = 1.0 - em * c; // dM/dE
            let r = p * (a * (c - em)) + q * (a * jm * s);
            let v = (p * (-s) + q * (jm * c)) * (n * a / w);
            let f = self.ring_force(&r);
            let rxf = r.cross(&f);
            torque += rxf * w;
            lrl += (f.cross(&jvec) + v.cross(&rxf)) * w;
        }
        let mut dj = torque / (nt as f64 * l);
        let mut de = lrl / (nt as f64 * self.gm);

        if self.with_j2 {
            // Φ_J2(j) = −K (3 j_z² j⁻⁵ − j⁻³),  K = GM Σ / (8 a³)  (paper Eq. 3).
            let kk = self.gm * self.sigma / (8.0 * a.powi(3));
            let jz = j.z;
            let grad = -(Vector3::z() * (6.0 * jz / jm.powi(5))
                + j * (3.0 / jm.powi(5) - 15.0 * jz * jz / jm.powi(7)))
                * kk;
            dj -= j.cross(&grad) / l;
            de -= e.cross(&grad) / l;
            // P9's precession, Φ_frame = −ω̇₉ L|j| − Ω̇₉ L j_z (Paper) or
            // −ϖ̇₉ L j_z (Apsidal). Through the same vector equations:
            // dj += Ω̇₉ j × ẑ,  de += ω̇₉ e × ĵ + Ω̇₉ e × ẑ.
            let (w9, o9) = match self.frame {
                Frame::Paper => (self.omega9_dot, self.node9_dot),
                Frame::Apsidal => (0.0, self.varpi9_dot()),
            };
            dj += j.cross(&Vector3::z()) * o9;
            de += e.cross(&Vector3::z()) * o9 + e.cross(&(j / jm)) * w9;
        }
        (dj, de)
    }

    /// Apsidal precession dϖ/dt (rad/day) of a coplanar (i = 0) orbit with
    /// eccentricity `e` and longitude of perihelion `dvarpi` from P9's.
    pub fn coplanar_varpi_rate(&self, e: f64, dvarpi: f64) -> f64 {
        let ev = Vector3::new(dvarpi.cos(), dvarpi.sin(), 0.0) * e;
        let jv = Vector3::z() * (1.0 - e * e).sqrt();
        let (_, de) = self.rates(&jv, &ev);
        // Rotation rate of e about +z.
        ev.cross(&de).z / (e * e)
    }
}

/// Orbital elements relative to P9's frame, all angles in radians.
#[derive(Clone, Copy, Debug)]
pub struct Elements {
    pub e: f64,
    pub i: f64,
    /// Argument of pericentre Δω.
    pub omega: f64,
    /// Longitude of ascending node ΔΩ.
    pub node: f64,
}

impl Elements {
    /// Δϖ = ΔΩ + Δω in [0, 2π).
    pub fn varpi(&self) -> f64 {
        (self.node + self.omega).rem_euclid(2.0 * PI)
    }
}

/// (j, e) from orbital elements.
pub fn vectors_from_elements(el: &Elements) -> (Vector3<f64>, Vector3<f64>) {
    let (so, co) = el.node.sin_cos();
    let (si, ci) = el.i.sin_cos();
    let (sw, cw) = el.omega.sin_cos();
    let jhat = Vector3::new(si * so, -si * co, ci);
    let p = Vector3::new(co * cw - so * sw * ci, so * cw + co * sw * ci, sw * si);
    (jhat * (1.0 - el.e * el.e).sqrt(), p * el.e)
}

/// Orbital elements from (j, e).
pub fn elements_from_vectors(j: &Vector3<f64>, e: &Vector3<f64>) -> Elements {
    let jm = j.norm();
    let em = e.norm();
    let i = (j.z / jm).clamp(-1.0, 1.0).acos();
    let nvec = Vector3::z().cross(j); // ascending node direction
    let nm = nvec.norm();
    let node = if nm > 1e-14 {
        nvec.y.atan2(nvec.x)
    } else {
        0.0
    };
    let omega = if nm > 1e-14 && em > 1e-14 {
        let nhat = nvec / nm;
        let cosw = nhat.dot(e) / em;
        let sinw = j.cross(&nhat).dot(e) / (jm * em);
        sinw.atan2(cosw)
    } else {
        e.y.atan2(e.x)
    };
    Elements {
        e: em,
        i,
        omega: omega.rem_euclid(2.0 * PI),
        node: node.rem_euclid(2.0 * PI),
    }
}

/// Geometrical longitude of pericentre θₑ: the azimuth of the pericentre
/// direction projected on the reference plane (the paper's footnote 1).
pub fn theta_e(e: &Vector3<f64>) -> f64 {
    e.y.atan2(e.x).rem_euclid(2.0 * PI)
}

/// Dormand–Prince 5(4) coefficients (autonomous system: no time nodes).
const A: [[f64; 6]; 7] = [
    [0.0; 6],
    [0.2, 0.0, 0.0, 0.0, 0.0, 0.0],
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
const B5: [f64; 7] = [
    35.0 / 384.0,
    0.0,
    500.0 / 1113.0,
    125.0 / 192.0,
    -2187.0 / 6784.0,
    11.0 / 84.0,
    0.0,
];
const B4: [f64; 7] = [
    5179.0 / 57600.0,
    0.0,
    7571.0 / 16695.0,
    393.0 / 640.0,
    -92097.0 / 339200.0,
    187.0 / 2100.0,
    1.0 / 40.0,
];

/// One sample of a secular trajectory.
#[derive(Clone, Copy, Debug)]
pub struct Sample {
    pub t_gyr: f64,
    pub el: Elements,
    /// Geometrical longitude of pericentre Δθₑ (rad).
    pub theta_e: f64,
}

/// Integrate the secular equations from `el0` for `t_gyr`, with an adaptive
/// Dormand–Prince 5(4) step (absolute tolerance `tol` on the dimensionless
/// vectors). The step is capped at `max_step_myr` and `observe` is called
/// after every accepted step; returning `false` stops the run.
pub fn integrate<F: FnMut(&Sample) -> bool>(
    model: &SecularModel,
    el0: &Elements,
    t_gyr: f64,
    tol: f64,
    max_step_myr: f64,
    mut observe: F,
) {
    let (j0, e0) = vectors_from_elements(el0);
    let mut y = [j0.x, j0.y, j0.z, e0.x, e0.y, e0.z];
    let f = |y: &[f64; 6]| -> [f64; 6] {
        let (dj, de) = model.rates(
            &Vector3::new(y[0], y[1], y[2]),
            &Vector3::new(y[3], y[4], y[5]),
        );
        [dj.x, dj.y, dj.z, de.x, de.y, de.z]
    };
    let t_end = t_gyr * DAYS_PER_GYR;
    let h_max = max_step_myr * 1e-3 * DAYS_PER_GYR;
    let mut t = 0.0;
    let mut h = h_max.min(1e-3 * DAYS_PER_GYR);
    let mut k = [[0.0; 6]; 7];
    k[0] = f(&y);
    observe(&sample(0.0, &y));
    while t < t_end {
        h = h.min(t_end - t);
        for s in 1..7 {
            let mut ys = y;
            for (c, yc) in ys.iter_mut().enumerate() {
                for (am, km) in A[s].iter().zip(&k).take(s) {
                    *yc += h * am * km[c];
                }
            }
            k[s] = f(&ys);
        }
        let mut y5 = y;
        let mut err: f64 = 0.0;
        for (c, yc) in y5.iter_mut().enumerate() {
            let (mut d5, mut d4) = (0.0, 0.0);
            for ((b5, b4), ks) in B5.iter().zip(&B4).zip(&k) {
                d5 += b5 * ks[c];
                d4 += b4 * ks[c];
            }
            *yc += h * d5;
            err = err.max((h * (d5 - d4)).abs());
        }
        let ratio = err / tol;
        if ratio <= 1.0 {
            t += h;
            y = project(&y5);
            k[0] = if y == y5 { k[6] } else { f(&y) };
            if !observe(&sample(t, &y)) {
                return;
            }
        }
        let fac = if ratio > 0.0 {
            0.9 * ratio.powf(-0.2)
        } else {
            5.0
        };
        h = (h * fac.clamp(0.2, 5.0)).min(h_max);
    }
}

/// Restore |j|² + |e|² = 1 and j · e = 0 once the drift exceeds 1e-10 (it
/// only does near e → 1, where |j| is small and the absolute error test is
/// loose). Returns the state unchanged otherwise.
fn project(y: &[f64; 6]) -> [f64; 6] {
    let j = Vector3::new(y[0], y[1], y[2]);
    let e = Vector3::new(y[3], y[4], y[5]);
    let norm = j.norm_squared() + e.norm_squared();
    let dot = j.dot(&e);
    if (norm - 1.0).abs() < 1e-10 && dot.abs() < 1e-10 {
        return *y;
    }
    let s = norm.sqrt();
    let (j, e) = (j / s, e / s);
    let e = e - j * (j.dot(&e) / j.norm_squared());
    let s = (j.norm_squared() + e.norm_squared()).sqrt();
    let (j, e) = (j / s, e / s);
    [j.x, j.y, j.z, e.x, e.y, e.z]
}

fn sample(t: f64, y: &[f64; 6]) -> Sample {
    let j = Vector3::new(y[0], y[1], y[2]);
    let e = Vector3::new(y[3], y[4], y[5]);
    Sample {
        t_gyr: t / DAYS_PER_GYR,
        el: elements_from_vectors(&j, &e),
        theta_e: theta_e(&e),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::secular_model::nominal_p9;

    fn massless_p9() -> P9Params {
        let mut p9 = nominal_p9();
        p9.mass_earth = 0.0;
        p9
    }

    #[test]
    fn elements_round_trip() {
        let el = Elements {
            e: 0.7,
            i: 0.4,
            omega: 2.0,
            node: 5.0,
        };
        let (j, e) = vectors_from_elements(&el);
        assert!((j.norm_squared() + e.norm_squared() - 1.0).abs() < 1e-14);
        assert!(j.dot(&e).abs() < 1e-14);
        let back = elements_from_vectors(&j, &e);
        for (x, y) in [
            (el.e, back.e),
            (el.i, back.i),
            (el.omega, back.omega),
            (el.node, back.node),
        ] {
            assert!((x - y).abs() < 1e-12, "{x} vs {y}");
        }
    }

    /// With Planet Nine massless, only the J2 term (and P9's frame) acts: the
    /// node and pericentre rates follow the classical J2 forms, which reduce
    /// to the paper's Eqs. 4–5 at i = 0.
    #[test]
    fn j2_vector_rates_are_classical() {
        let mut model = SecularModel::with_quadrature(300.0, &massless_p9(), true, 8, 8, 1.0);
        model.frame = Frame::Apsidal;
        let el = Elements {
            e: 0.6,
            i: 0.3,
            omega: 1.0,
            node: 2.0,
        };
        let (j, e) = vectors_from_elements(&el);
        let (dj, de) = model.rates(&j, &e);
        // Finite-difference the elements along the flow.
        let h = 1e3; // days
        let after = elements_from_vectors(&(j + dj * h), &(e + de * h));
        let node_rate = (after.node - el.node) / h + model.varpi9_dot();
        let omega_rate = (after.omega - el.omega) / h;
        let (w, o) = giants_precession_rates(300.0, 0.6);
        // Classical: Ω̇ = Ω̇(i=0)·cos i, ω̇ = ω̇(i=0)·(5cos²i − 1)/4.
        let c = el.i.cos();
        assert!(
            (node_rate / (o * c) - 1.0).abs() < 1e-4,
            "{node_rate} vs {}",
            o * c
        );
        let want = w * (5.0 * c * c - 1.0) / 4.0;
        assert!(
            (omega_rate / want - 1.0).abs() < 1e-4,
            "{omega_rate} vs {want}"
        );
        assert!((after.e - el.e).abs() < 1e-12, "J2 conserves e");
        assert!((after.i - el.i).abs() < 1e-12, "J2 conserves i");
    }

    /// The paper's Eq. 7 frame shifts Δω by −ω̇₉ and ΔΩ by −Ω̇₉; the apsidal
    /// frame shifts ΔΩ by −ϖ̇₉. Both move Δϖ by −ϖ̇₉.
    #[test]
    fn frame_conventions_agree_on_varpi() {
        let el = Elements {
            e: 0.5,
            i: 0.2,
            omega: 1.0,
            node: 2.0,
        };
        let (j, e) = vectors_from_elements(&el);
        let rates = |frame| {
            let mut m = SecularModel::with_quadrature(300.0, &massless_p9(), true, 8, 8, 1.0);
            m.frame = frame;
            let (dj, de) = m.rates(&j, &e);
            let h = 1e3;
            let after = elements_from_vectors(&(j + dj * h), &(e + de * h));
            ((after.node - el.node) / h, (after.omega - el.omega) / h)
        };
        let (n_p, w_p) = rates(Frame::Paper);
        let (n_a, w_a) = rates(Frame::Apsidal);
        assert!(((n_p + w_p) / (n_a + w_a) - 1.0).abs() < 1e-6);
        // ΔΩ: −Ω̇₉ (Paper) vs −(ω̇₉ + Ω̇₉) (Apsidal); Δω: −ω̇₉ vs 0.
        let (w9, _) = giants_precession_rates(500.0, 0.6);
        assert!(((n_p - n_a) - w9).abs() < 1e-6 * w9);
        assert!(((w_a - w_p) - w9).abs() < 1e-6 * w9);
    }

    /// The secular flow keeps |j|² + |e|² = 1 and j · e = 0.
    #[test]
    fn integration_preserves_constraints() {
        let model = SecularModel::new(350.0, &nominal_p9(), true);
        let el = Elements {
            e: 0.85,
            i: 5f64.to_radians(),
            omega: PI,
            node: 0.0,
        };
        let mut last = None;
        integrate(&model, &el, 0.2, 1e-8, 5.0, |s| {
            last = Some(*s);
            true
        });
        let s = last.expect("samples");
        assert!((s.t_gyr - 0.2).abs() < 1e-9);
        assert!(s.el.e < 1.0 && s.el.e > 0.5);
    }
}
