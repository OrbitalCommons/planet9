//! Laplace-Lagrange nodal frequencies of Section 5.2.
//!
//! The paper sums the four giant planets' contributions to the nodal
//! precession of a belt particle at a_CC = 44.5 AU (Eq. 15), takes Neptune's
//! eigenfrequency s8, and forms the forced inclination
//! i_forced = i_N |B_n| / |s8 − B|. Here B, B_n and s8 are computed from the
//! Laplace-Lagrange inclination matrix (Murray & Dermott 1999, Eqs. 7.10-7.11
//! and 7.58), with the Laplace coefficient from p9-core.

use nalgebra::Matrix4;
use p9_core::analysis::secular::laplace_coefficient;
use p9_core::constants::{
    A_NEPTUNE_AU, EARTH_MASS_SOLAR, MASS_JUPITER_SOLAR, MASS_NEPTUNE_SOLAR, MASS_SATURN_SOLAR,
    MASS_URANUS_SOLAR, TWO_PI,
};

/// Giant-planet semimajor axes (AU), Jupiter to Neptune.
pub const A_GIANTS_AU: [f64; 4] = [5.2026, 9.5549, 19.2184, A_NEPTUNE_AU];
/// Giant-planet masses (M☉), Jupiter to Neptune.
pub const M_GIANTS: [f64; 4] = [
    MASS_JUPITER_SOLAR,
    MASS_SATURN_SOLAR,
    MASS_URANUS_SOLAR,
    MASS_NEPTUNE_SOLAR,
];

/// Reference belt semimajor axis a_CC (Sec. 5.2), AU.
pub const A_CC_AU: f64 = 44.5;

const RAD_PER_YR_TO_ARCSEC_PER_YR: f64 = 206_264.806_247;

/// Mean motion (rad/yr) at `a` AU about one solar mass plus `m` (M☉).
fn mean_motion(a: f64, m: f64) -> f64 {
    TWO_PI * ((1.0 + m) / a.powi(3)).sqrt()
}

/// Coupling n/4 · m_k/(1+m_j) · α ᾱ b_{3/2}^{(1)}(α) of a body at `a_j`
/// (mass `m_j`) to a perturber of mass `m_k` at `a_k`, rad/yr (positive).
fn coupling(a_j: f64, m_j: f64, a_k: f64, m_k: f64) -> f64 {
    let (alpha, alpha_bar) = if a_k > a_j {
        (a_j / a_k, a_j / a_k)
    } else {
        (a_k / a_j, 1.0)
    };
    mean_motion(a_j, m_j) / 4.0 * m_k / (1.0 + m_j)
        * alpha
        * alpha_bar
        * laplace_coefficient(1.5, 1, alpha, 0.0)
}

/// Free nodal precession rate B (arcsec/yr) of a test particle at `a` AU from
/// the four giants, and Neptune's share B_n. Both negative.
pub fn particle_nodal_rates(a: f64) -> (f64, f64) {
    let parts: Vec<f64> = (0..4)
        .map(|k| -coupling(a, 0.0, A_GIANTS_AU[k], M_GIANTS[k]) * RAD_PER_YR_TO_ARCSEC_PER_YR)
        .collect();
    (parts.iter().sum(), parts[3])
}

/// Nodal eigenfrequencies of the four giants (arcsec/yr), sorted by
/// magnitude: s5 = 0, then s8, s7, s6.
pub fn giant_nodal_eigenfrequencies() -> [f64; 4] {
    let mut b = Matrix4::<f64>::zeros();
    for j in 0..4 {
        for k in 0..4 {
            if j == k {
                continue;
            }
            let c = coupling(A_GIANTS_AU[j], M_GIANTS[j], A_GIANTS_AU[k], M_GIANTS[k]);
            b[(j, j)] -= c;
            b[(j, k)] += c;
        }
    }
    let ev = b.complex_eigenvalues();
    let mut s: Vec<f64> = ev
        .iter()
        .map(|z| z.re * RAD_PER_YR_TO_ARCSEC_PER_YR)
        .collect();
    s.sort_by(|x, y| x.abs().total_cmp(&y.abs()));
    [s[0], s[1], s[2], s[3]]
}

/// Neptune's nodal eigenfrequency s8 (arcsec/yr).
pub fn s8() -> f64 {
    giant_nodal_eigenfrequencies()[1]
}

/// Forced inclination i_N |B_n| / |s_N − B| (same angular unit as `i_n`).
pub fn forced_inclination(i_n: f64, b_n: f64, s_n: f64, b: f64) -> f64 {
    i_n * b_n.abs() / (s_n - b).abs()
}

/// Nodal rate (arcsec/yr) of a body at `a1` AU from a planetesimal ring
/// between `a_in` and `a_out` of total mass `m_earth` (M⊕) and surface
/// density Σ ∝ a^`power` (Eq. 16), by midpoint quadrature over `n` rings.
/// Valid only for `a1` well outside the ring (the classical coefficient
/// diverges at α → 1).
pub fn ring_nodal_rate(a1: f64, a_in: f64, a_out: f64, m_earth: f64, power: f64, n: usize) -> f64 {
    let da = (a_out - a_in) / n as f64;
    let weights: Vec<f64> = (0..n)
        .map(|k| {
            let a = a_in + (k as f64 + 0.5) * da;
            a.powf(power + 1.0)
        })
        .collect();
    let norm: f64 = weights.iter().sum();
    let m_tot = m_earth * EARTH_MASS_SOLAR;
    (0..n)
        .map(|k| {
            let a = a_in + (k as f64 + 0.5) * da;
            -coupling(a1, 0.0, a, m_tot * weights[k] / norm) * RAD_PER_YR_TO_ARCSEC_PER_YR
        })
        .sum()
}
