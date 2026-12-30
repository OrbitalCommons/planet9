//! Linear Laplace-Lagrange secular theory for the inclinations of the four
//! giant planets, the local Laplace plane of a test particle, and the
//! invariable plane.
//!
//! Murray & Dermott (1999) §7.2-7.4 and §7.7, in the complex form
//! z = q + i p with (q, p) = (sin i cos Ω, sin i sin Ω) (the paper's Eq. 6).
//! The planetary inclination matrix
//!
//! ```text
//!   B_jj = −n_j/4 Σ_{k≠j} (m_k/M☉) α_jk ᾱ_jk b_{3/2}^{(1)}(α_jk)
//!   B_jk = +n_j/4 (m_k/M☉) α_jk ᾱ_jk b_{3/2}^{(1)}(α_jk)
//! ```
//!
//! is symmetrised by Λ_j = m_j √a_j (the angular-momentum weight), so its
//! eigenfrequencies f_k are real; one of them is zero (the invariable-plane
//! mode). A test particle at semimajor axis a has nodal rate B(a) and
//! couplings B_j(a) of the same form; its forced inclination at epoch is
//!
//! ```text
//!   z_forced = Σ_k μ_k / (f_k − B),   μ_k = Σ_j B_j V_jk c_k,
//! ```
//!
//! where V are the eigenvectors of B and c_k the mode amplitudes that
//! reproduce the planets' present z_j. The Laplace plane is singular where
//! B(a) = f_k: the ν18 secular resonance is the root with the
//! Neptune-dominated mode.
//!
//! Simplification: the planets' osculating J2000 heliocentric elements stand
//! in for mean elements, and the m_k/(M☉ + m_j) mass factor is taken as
//! m_k/M☉ (relative error ≲ 10⁻³, which keeps the matrix exactly
//! symmetrisable).

use nalgebra::{DMatrix, DVector, SymmetricEigen};
use p9_core::analysis::secular::laplace_coefficient;
use p9_core::constants::GM_SUN;
use p9_core::initial_conditions::planets::giant_planets_j2000;
use p9_core::types::{cartesian_to_elements, MassiveBody};

/// One planet in the secular model.
#[derive(Debug, Clone)]
pub struct SecularPlanet {
    pub name: String,
    /// Mass in solar masses.
    pub mass: f64,
    /// Semimajor axis (AU).
    pub a: f64,
    /// (q, p) = (sin i cos Ω, sin i sin Ω), ecliptic J2000.
    pub q: f64,
    pub p: f64,
}

/// The giant planets' secular system: eigenfrequencies and the modal
/// decomposition of the present-day inclination vectors.
#[derive(Debug, Clone)]
pub struct SecularSystem {
    pub planets: Vec<SecularPlanet>,
    /// Eigenfrequencies f_k (rad/day), ascending.
    pub frequencies: Vec<f64>,
    /// Eigenvectors of B as columns (V_jk).
    eigvecs: DMatrix<f64>,
    /// Mode amplitudes for q (real part) and p (imaginary part).
    amp_q: DVector<f64>,
    amp_p: DVector<f64>,
}

fn mean_motion(a: f64) -> f64 {
    (GM_SUN / (a * a * a)).sqrt()
}

/// α ᾱ b_{3/2}^{(1)}(α) for bodies at `a_self` (the precessing one) and
/// `a_other` (the perturber).
fn coupling(a_self: f64, a_other: f64) -> f64 {
    if a_other < a_self {
        // Interior perturber: α = a_other/a_self, ᾱ = 1.
        let alpha = a_other / a_self;
        alpha * laplace_coefficient(1.5, 1, alpha, 0.0)
    } else {
        // Exterior perturber: α = ᾱ = a_self/a_other.
        let alpha = a_self / a_other;
        alpha * alpha * laplace_coefficient(1.5, 1, alpha, 0.0)
    }
}

fn secular_planet(body: &MassiveBody) -> SecularPlanet {
    let el = cartesian_to_elements(&body.state, GM_SUN + body.gm);
    SecularPlanet {
        name: body.name.clone(),
        mass: body.mass,
        a: el.a,
        q: el.i.sin() * el.omega_big.cos(),
        p: el.i.sin() * el.omega_big.sin(),
    }
}

impl SecularSystem {
    /// The four giant planets at J2000 (p9-core DE440 states).
    pub fn giant_planets() -> Self {
        let planets: Vec<SecularPlanet> =
            giant_planets_j2000().iter().map(secular_planet).collect();
        Self::new(planets)
    }

    pub fn new(planets: Vec<SecularPlanet>) -> Self {
        let n = planets.len();
        let mut b = DMatrix::<f64>::zeros(n, n);
        for j in 0..n {
            let nj = mean_motion(planets[j].a);
            for k in 0..n {
                if k == j {
                    continue;
                }
                let c = 0.25 * nj * planets[k].mass * coupling(planets[j].a, planets[k].a);
                b[(j, k)] = c;
                b[(j, j)] -= c;
            }
        }
        // Λ_j B_jk is symmetric with Λ_j = m_j √a_j.
        let lam: Vec<f64> = planets.iter().map(|pl| pl.mass * pl.a.sqrt()).collect();
        let mut s = DMatrix::<f64>::zeros(n, n);
        for j in 0..n {
            for k in 0..n {
                s[(j, k)] = lam[j].sqrt() * b[(j, k)] / lam[k].sqrt();
            }
        }
        let s = 0.5 * (&s + s.transpose());
        let eig = SymmetricEigen::new(s);
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&x, &y| eig.eigenvalues[x].total_cmp(&eig.eigenvalues[y]));
        let frequencies: Vec<f64> = order.iter().map(|&k| eig.eigenvalues[k]).collect();
        let u = DMatrix::from_fn(n, n, |j, k| eig.eigenvectors[(j, order[k])]);
        // V = Λ^{-1/2} U, and z = V c  ⇒  c = Uᵀ Λ^{1/2} z.
        let eigvecs = DMatrix::from_fn(n, n, |j, k| u[(j, k)] / lam[j].sqrt());
        let zq = DVector::from_fn(n, |j, _| lam[j].sqrt() * planets[j].q);
        let zp = DVector::from_fn(n, |j, _| lam[j].sqrt() * planets[j].p);
        let amp_q = u.transpose() * zq;
        let amp_p = u.transpose() * zp;
        Self {
            planets,
            frequencies,
            eigvecs,
            amp_q,
            amp_p,
        }
    }

    /// Present-day (q, p) of planet `j` rebuilt from the modes (a
    /// consistency check on the decomposition).
    pub fn planet_qp_from_modes(&self, j: usize) -> (f64, f64) {
        let n = self.planets.len();
        let mut q = 0.0;
        let mut p = 0.0;
        for k in 0..n {
            q += self.eigvecs[(j, k)] * self.amp_q[k];
            p += self.eigvecs[(j, k)] * self.amp_p[k];
        }
        (q, p)
    }

    /// Test-particle nodal rate B(a) (rad/day, negative).
    pub fn particle_b(&self, a: f64) -> f64 {
        -self.particle_couplings(a).iter().sum::<f64>()
    }

    fn particle_couplings(&self, a: f64) -> Vec<f64> {
        let n = mean_motion(a);
        self.planets
            .iter()
            .map(|pl| 0.25 * n * pl.mass * coupling(a, pl.a))
            .collect()
    }

    /// Forced (Laplace-plane) inclination vector (q, p) at semimajor axis
    /// `a` (AU), J2000 epoch.
    pub fn laplace_qp(&self, a: f64) -> (f64, f64) {
        let bj = self.particle_couplings(a);
        let b = -bj.iter().sum::<f64>();
        let n = self.planets.len();
        let mut q = 0.0;
        let mut p = 0.0;
        for k in 0..n {
            let weight: f64 = (0..n).map(|j| bj[j] * self.eigvecs[(j, k)]).sum::<f64>()
                / (self.frequencies[k] - b);
            q += weight * self.amp_q[k];
            p += weight * self.amp_p[k];
        }
        (q, p)
    }

    /// Index of the slowest nonzero (Neptune-dominated, s8) mode.
    pub fn neptune_mode(&self) -> usize {
        let nep = self.planets.len() - 1;
        (0..self.planets.len())
            .filter(|&k| self.frequencies[k].abs() > 1e-12 * self.frequencies[0].abs())
            .max_by(|&x, &y| {
                self.eigvecs[(nep, x)]
                    .abs()
                    .total_cmp(&self.eigvecs[(nep, y)].abs())
            })
            .unwrap_or(0)
    }

    /// Semimajor axis (AU) in [a_lo, a_hi] where B(a) equals the
    /// eigenfrequency of `mode`, by bisection (the ν secular resonance).
    pub fn secular_resonance_a(&self, mode: usize, a_lo: f64, a_hi: f64) -> Option<f64> {
        let f = self.frequencies[mode];
        let g = |a: f64| self.particle_b(a) - f;
        let (mut lo, mut hi) = (a_lo, a_hi);
        if g(lo) * g(hi) > 0.0 {
            return None;
        }
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if g(lo) * g(mid) <= 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        Some(0.5 * (lo + hi))
    }
}

/// Unit normal of the invariable plane of the four giant planets (Σ m r×v),
/// ecliptic J2000.
pub fn invariable_pole() -> [f64; 3] {
    let mut l = [0.0_f64; 3];
    for body in giant_planets_j2000() {
        let h = body.state.pos.cross(&body.state.vel) * body.mass;
        l[0] += h.x;
        l[1] += h.y;
        l[2] += h.z;
    }
    let norm = (l[0] * l[0] + l[1] * l[1] + l[2] * l[2]).sqrt();
    [l[0] / norm, l[1] / norm, l[2] / norm]
}

/// Orbit normal of Neptune at J2000.
pub fn neptune_pole() -> [f64; 3] {
    let bodies = giant_planets_j2000();
    let nep = &bodies[3];
    let h = nep.state.pos.cross(&nep.state.vel);
    let n = h.norm();
    [h.x / n, h.y / n, h.z / n]
}

/// Unit pole from (q, p) per the paper's Eq. 5-6: J = (p, −q, s).
pub fn pole_from_qp(q: f64, p: f64) -> [f64; 3] {
    [p, -q, (1.0 - q * q - p * p).max(0.0).sqrt()]
}

/// Nominal semimajor axis of Neptune's exterior j:k resonance (j > k),
/// a = a_N (j/k)^{2/3}, with Neptune's osculating J2000 a.
pub fn resonance_a(system: &SecularSystem, j: u32, k: u32) -> f64 {
    let a_n = system.planets[system.planets.len() - 1].a;
    a_n * (j as f64 / k as f64).powf(2.0 / 3.0)
}
