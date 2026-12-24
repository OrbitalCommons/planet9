//! Maximum eccentricity of an inner test particle under a circular outer
//! perturber, from energy conservation on the doubly averaged Hamiltonian
//! (paper §3, Eqn 12 with `ε_SA = 0`).
//!
//! With the perturber on a circular orbit the double-averaged problem has one
//! degree of freedom: `j_z = √(1−e²) cos i` is conserved and the orbit starting
//! at `e = 0, i = i₀` reaches `e_max` at `ω = π/2`. We solve
//! `H(0, i₀) = H(e_max, i(e_max), π/2)` for two Hamiltonians:
//!
//! - the exact ring average of `1/Δ` ([`ring_hamiltonian`], p9-core's
//!   Gauss-ring quadrature): the paper's "double-averaged" curve;
//! - the interior multipole expansion truncated at `(a₁/a₂)^n_max`
//!   ([`multipole_hamiltonian`]): `n_max = 2` is the quadrupole limit
//!   `√(1 − 5/3 cos² i₀)`, `n_max = 8` is the paper's "semi-analytical (n=8)"
//!   curve in the `m₂ → 0` limit.

use std::f64::consts::{FRAC_PI_2, PI};

use p9_core::analysis::secular::numerical_secular_hamiltonian;

/// Quadrature nodes per anomaly for the ring average. The circular ring makes
/// the outer average exact for any node count; the inner average is spectral
/// in the node count for non-crossing orbits.
pub const N_QUAD: usize = 256;

/// Exact doubly averaged Hamiltonian (units `G m₂ / a₂ = 1`, `a₂ = 1`) for a
/// test particle at `a₁ = alpha` with eccentricity `e`, inclination `i` to the
/// circular perturber's plane and argument of pericentre `omega`.
pub fn ring_hamiltonian(alpha: f64, e: f64, i: f64, omega: f64) -> f64 {
    numerical_secular_hamiltonian(alpha, e, i, omega, 0.0, 1.0, 0.0, 1.0, N_QUAD, 0.0)
}

/// Doubly averaged Hamiltonian from the interior multipole expansion truncated
/// at order `n_max` in `α` (same units as [`ring_hamiltonian`]).
///
/// The ring average of `1/Δ` for `r < a₂` is
/// `Σ_n (r/a₂)^n P_n(0) P_n(z/r) / a₂` (odd `n` vanish); the inner-orbit
/// average is done by trapezoid quadrature in eccentric anomaly with weight
/// `1 − e cos E`.
pub fn multipole_hamiltonian(alpha: f64, e: f64, i: f64, omega: f64, n_max: usize) -> f64 {
    let (si, _) = i.sin_cos();
    let (sw, cw) = omega.sin_cos();
    let b = (1.0 - e * e).sqrt();
    let de = 2.0 * PI / N_QUAD as f64;
    let mut sum = 0.0;
    for k in 0..N_QUAD {
        let ea = (k as f64 + 0.5) * de;
        let x = alpha * (ea.cos() - e);
        let y = alpha * b * ea.sin();
        let r = alpha * (1.0 - e * ea.cos());
        let mu = si * (sw * x + cw * y) / r;
        // Legendre recurrence for P_n(μ); P_n(0) for even n follows
        // P_0(0) = 1, P_n(0) = −(n−1)/n · P_{n−2}(0).
        let (mut p_prev, mut p_cur) = (1.0, mu);
        let mut p_zero = 1.0;
        let mut term = 1.0;
        for n in 2..=n_max {
            let p_next = ((2 * n - 1) as f64 * mu * p_cur - (n - 1) as f64 * p_prev) / n as f64;
            p_prev = p_cur;
            p_cur = p_next;
            if n % 2 == 0 {
                p_zero *= -((n - 1) as f64) / n as f64;
                term += p_zero * r.powi(n as i32) * p_cur;
            }
        }
        sum += (1.0 - e * ea.cos()) * term;
    }
    -sum / N_QUAD as f64
}

/// Maximum eccentricity reached from `e = 0, i = i0` (radians) under a
/// Hamiltonian `h(e, i, ω)` with `j_z = cos i₀` conserved (Eqn 12).
pub fn emax_from_circular(i0: f64, h: impl Fn(f64, f64, f64) -> f64) -> f64 {
    let jz = i0.cos();
    let h0 = h(0.0, i0, FRAC_PI_2);
    let f = |e: f64| {
        let ci = (jz / (1.0 - e * e).sqrt()).clamp(-1.0, 1.0);
        h(e, ci.acos(), FRAC_PI_2) - h0
    };
    // j_z conservation bounds e by sin i₀.
    let e_top = (1.0 - jz * jz).sqrt() * (1.0 - 1e-12);
    let n_scan = 400;
    let e_start = 1e-3;
    let s0 = f(e_start).signum();
    let mut lo = e_start;
    let mut hi = e_top;
    for k in 1..=n_scan {
        let e = e_start + (e_top - e_start) * k as f64 / n_scan as f64;
        if f(e).signum() != s0 {
            hi = e;
            break;
        }
        lo = e;
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if f(mid).signum() == s0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Double-averaged `e_max` (exact ring average) for semi-major-axis ratio
/// `alpha` and initial inclination `i0` (radians).
pub fn emax_double_averaged(alpha: f64, i0: f64) -> f64 {
    emax_from_circular(i0, |e, i, w| ring_hamiltonian(alpha, e, i, w))
}

/// Multipole `e_max` truncated at order `n_max` (`n_max = 8`: the paper's
/// semi-analytical curve with `m₂ → 0`).
pub fn emax_multipole(alpha: f64, i0: f64, n_max: usize) -> f64 {
    emax_from_circular(i0, |e, i, w| multipole_hamiltonian(alpha, e, i, w, n_max))
}

/// Quadrupole-limit maximum eccentricity `√(1 − 5/3 cos² i₀)` (§5).
pub fn emax_quadrupole(i0: f64) -> f64 {
    (1.0 - 5.0 / 3.0 * i0.cos().powi(2)).sqrt()
}
