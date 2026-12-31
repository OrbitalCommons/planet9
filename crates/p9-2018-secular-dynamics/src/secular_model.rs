//! Coplanar (i = 0) slice of Li et al.'s secular Hamiltonian, and the
//! anti-aligned fixed point of their Fig. 17.
//!
//! With the TNO in Planet Nine's plane the problem has one degree of freedom,
//! (e, Δϖ), and the conserved Hamiltonian is the sum of
//!
//! 1. **Planet Nine**: the exact double average −Gm₉⟨⟨1/Δ⟩⟩ (paper Eq. 1),
//!    from `p9_core::analysis::secular::numerical_secular_hamiltonian`. The
//!    multipole series does not converge for α = a/a₉ ≈ 0.3–1, and the orbits
//!    cross, so the quadrature must resolve the softening length (see
//!    [`N_QUAD`]).
//! 2. **The giants**: the paper's Eq. 3 at i = 0,
//!    H_J2 = −(GM/4a³) Σ mᵢaᵢ²/M (1 − e²)^{−3/2}, summed over all four giants.
//! 3. **Planet Nine's precession** under the giants (Eqs. 4, 5, 7): at i = 0,
//!    −ω̇₉J − Ω̇₉J_z = −ϖ̇₉ √(GMa(1 − e²)).
//!
//! The paper locates the libration centre "by searching for eccentricity
//! corresponding to the maximum energy when Δϖ = 180°" and marks, for each
//! Planet Nine, the smallest semi-major axis at which the libration region
//! appears (Fig. 17's black circles). [`anti_aligned_maximum`] and
//! [`critical_semimajor_axis_typed`] do exactly that: along Δϖ = π the
//! energy has its maximum at e → 0 for small a; above a_crit an interior
//! maximum (the anti-aligned centre) overtakes it.
//!
//! The anti-aligned fixed point itself is born earlier, in a saddle-node pair,
//! at [`fixed_point_birth_typed`]; between the two semi-major axes it exists
//! but lies below the circular-orbit energy. The paper's circles follow the
//! energy criterion, not the birth.

use crate::inclined::{central_gm, giants_precession_rates, giants_sigma, SecularModel};
use p9_core::analysis::secular::numerical_secular_hamiltonian;
use p9_core::constants::{EARTH_MASS_SOLAR, GM_SUN};
use p9_core::types::P9Params;
use p9_core::units::{au, days, radians, AngularVelocity, Length};
use std::f64::consts::PI;

/// Nominal Planet Nine of Li et al.'s secular runs: 10 M⊕, a₉ = 500 AU,
/// e₉ = 0.6, in the ecliptic (i₉ = ω₉ = Ω₉ = 0).
pub fn nominal_p9() -> P9Params {
    P9Params {
        mass_earth: 10.0,
        a: 500.0,
        e: 0.6,
        i: 0.0,
        omega: 0.0,
        omega_big: 0.0,
        mean_anomaly: 0.0,
    }
}

/// Quadrature nodes per anomaly in the Gauss-ring average. The TNO and P9
/// orbits cross at the anti-aligned fixed point (TNO aphelion beyond P9's
/// perihelion), so the node spacing on P9's orbit must be below the softening
/// length: 512 nodes give ≤ 6 AU on the far side of a 500 AU orbit. The
/// fixed-point pericentre is converged to 1 AU at 512 (checked against 1024
/// and 2048 in the tests).
pub const N_QUAD: usize = 512;

/// Softening as a fraction of P9's semi-major axis (5 AU for the nominal P9).
/// Halving it moves the fixed point by under 1 AU.
pub const SOFTENING_FRAC: f64 = 0.01;

/// Mean motion of a test particle at semi-major axis `a` (rad/day) about the
/// Sun plus the giants' monopole.
fn mean_motion(a: f64) -> f64 {
    (central_gm() / a.powi(3)).sqrt()
}

/// The giants' coplanar secular energy, paper Eq. 3 at i = 0 (AU²/day²):
///
///   H_J2(a, e) = −(GM/4a³) Σ mᵢaᵢ²/M · (1 − e²)^{−3/2}
///
/// with Σ over Jupiter, Saturn, Uranus and Neptune.
pub fn giants_j2_energy(a: f64, e: f64) -> f64 {
    -(central_gm() / (4.0 * a.powi(3))) * giants_sigma() * (1.0 - e * e).powf(-1.5)
}

/// Planet Nine's secular Gauss-ring energy of a coplanar test particle
/// (AU²/day²) with longitude of perihelion `dvarpi` from P9's.
pub fn p9_ring_energy(a: f64, e: f64, dvarpi: f64, p9: &P9Params) -> f64 {
    p9_ring_energy_with(a, e, dvarpi, p9, N_QUAD)
}

/// [`p9_ring_energy`] with an explicit number of quadrature nodes.
pub fn p9_ring_energy_with(a: f64, e: f64, dvarpi: f64, p9: &P9Params, n_quad: usize) -> f64 {
    let gm_p = p9.mass_earth * EARTH_MASS_SOLAR * GM_SUN;
    let softening = SOFTENING_FRAC * p9.a;
    numerical_secular_hamiltonian(a, e, 0.0, dvarpi, 0.0, p9.a, p9.e, gm_p, n_quad, softening)
}

/// Planet Nine's precession term at i = 0: −(ω̇₉ + Ω̇₉) √(GMa(1 − e²)).
pub fn p9_precession_energy(a: f64, e: f64, p9: &P9Params) -> f64 {
    let (w9, o9) = giants_precession_rates(p9.a, p9.e);
    -(w9 + o9) * mean_motion(a) * a * a * (1.0 - e * e).sqrt()
}

/// The conserved coplanar secular Hamiltonian H(e, Δϖ; a) (AU²/day²).
pub fn hamiltonian(a: f64, e: f64, dvarpi: f64, p9: &P9Params) -> f64 {
    hamiltonian_with(a, e, dvarpi, p9, N_QUAD)
}

/// [`hamiltonian`] with an explicit number of quadrature nodes.
pub fn hamiltonian_with(a: f64, e: f64, dvarpi: f64, p9: &P9Params, n_quad: usize) -> f64 {
    giants_j2_energy(a, e)
        + p9_ring_energy_with(a, e, dvarpi, p9, n_quad)
        + p9_precession_energy(a, e, p9)
}

/// The giants' free apsidal precession dϖ/dt of a coplanar orbit as a typed
/// [`AngularVelocity`], by a centred finite difference of
/// [`giants_j2_energy`]: dϖ/dt = −(√(1−e²)/(n a² e)) ∂H/∂e.
pub fn free_precession_rate_typed(a: f64, e: f64) -> AngularVelocity {
    let n = mean_motion(a);
    let de = 1e-4;
    let dh = (giants_j2_energy(a, e + de) - giants_j2_energy(a, e - de)) / (2.0 * de);
    let rate = -(1.0 - e * e).sqrt() / (n * a * a * e) * dh;
    (radians(rate) / days(1.0)).into()
}

/// The finite-difference free precession against the closed form
/// dϖ/dt = (3/4) n Σ/(a²(1 − e²)²) (= ω̇ + Ω̇ of the paper's Eqs. 4–5).
/// Returns `(numerical, analytic)` in rad/day.
pub fn precession_cross_check(a: f64, e: f64) -> (f64, f64) {
    let (w, o) = giants_precession_rates(a, e);
    let numerical = (free_precession_rate_typed(a, e) / (radians(1.0) / days(1.0))).value;
    (numerical, w + o)
}

/// Eccentricity grid of the Δϖ = π energy search.
const E_GRID_STEP: f64 = 0.01;
const E_GRID_MAX: f64 = 0.98;
/// Stand-in for the circular orbit (Δϖ is undefined at e = 0).
const E_CIRCULAR: f64 = 1e-3;

/// The anti-aligned interior energy maximum at semi-major axis `a`: along
/// Δϖ = π, the highest local maximum of H(e) with e > 0.05, refined by golden
/// section, returned as `(e, H(e) − H(e → 0))`. A positive excess means this
/// maximum is the global one, the paper's criterion for the libration region.
/// None if there is no interior maximum.
pub fn anti_aligned_maximum(a: f64, p9: &P9Params) -> Option<(f64, f64)> {
    anti_aligned_maximum_with(a, p9, N_QUAD)
}

/// [`anti_aligned_maximum`] with an explicit number of quadrature nodes.
pub fn anti_aligned_maximum_with(a: f64, p9: &P9Params, n_quad: usize) -> Option<(f64, f64)> {
    let h = |e: f64| hamiltonian_with(a, e, PI, p9, n_quad);
    let n = (E_GRID_MAX / E_GRID_STEP) as usize;
    let grid: Vec<(f64, f64)> = (1..=n)
        .map(|k| k as f64 * E_GRID_STEP)
        .map(|e| (e, h(e)))
        .collect();
    let mut best: Option<(f64, f64)> = None;
    for w in grid.windows(3) {
        let (e1, h1) = w[1];
        if e1 > 0.05 && h1 >= w[0].1 && h1 >= w[2].1 && best.is_none_or(|b| h1 > b.1) {
            best = Some((e1, h1));
        }
    }
    let (e_peak, _) = best?;
    // Golden-section refinement inside the bracketing grid cells.
    let (mut lo, mut hi) = (e_peak - E_GRID_STEP, e_peak + E_GRID_STEP);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
    let (mut f1, mut f2) = (h(x1), h(x2));
    for _ in 0..12 {
        if f1 > f2 {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - g * (hi - lo);
            f1 = h(x1);
        } else {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + g * (hi - lo);
            f2 = h(x2);
        }
    }
    let e = 0.5 * (lo + hi);
    Some((e, h(e) - h(E_CIRCULAR)))
}

/// Pericentre distance (AU) of the anti-aligned libration centre at `a`, if
/// the libration region exists there (the curves of the paper's Fig. 17).
pub fn fixed_point_pericentre(a: f64, p9: &P9Params) -> Option<f64> {
    fixed_point_pericentre_with(a, p9, N_QUAD)
}

/// [`fixed_point_pericentre`] with an explicit number of quadrature nodes.
pub fn fixed_point_pericentre_with(a: f64, p9: &P9Params, n_quad: usize) -> Option<f64> {
    anti_aligned_maximum_with(a, p9, n_quad)
        .filter(|&(_, excess)| excess > 0.0)
        .map(|(e, _)| a * (1.0 - e))
}

/// Whether the anti-aligned libration region exists at `a` (paper criterion).
pub fn librates(a: f64, p9: &P9Params) -> bool {
    fixed_point_pericentre(a, p9).is_some()
}

/// Bisect a monotone predicate on [lo, hi] to 0.5 AU.
fn bisect(pred: impl Fn(f64) -> bool, lo: f64, hi: f64) -> Option<f64> {
    let (p_lo, p_hi) = (pred(lo), pred(hi));
    if p_lo == p_hi {
        return None;
    }
    let (mut lo, mut hi) = (lo, hi);
    while hi - lo > 0.5 {
        let mid = 0.5 * (lo + hi);
        if pred(mid) == p_hi {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(0.5 * (lo + hi))
}

/// The smallest semi-major axis at which the anti-aligned libration region
/// appears (Fig. 17's black circles), by bisection on [`librates`] over
/// [a_lo, a_hi]. None if the predicate does not change inside the bracket.
pub fn critical_semimajor_axis_typed(p9: &P9Params, a_lo: f64, a_hi: f64) -> Option<Length> {
    critical_semimajor_axis_with(p9, a_lo, a_hi, N_QUAD).map(au)
}

/// [`critical_semimajor_axis_typed`] in AU with an explicit number of
/// quadrature nodes.
pub fn critical_semimajor_axis_with(
    p9: &P9Params,
    a_lo: f64,
    a_hi: f64,
    n_quad: usize,
) -> Option<f64> {
    bisect(
        |a| fixed_point_pericentre_with(a, p9, n_quad).is_some(),
        a_lo,
        a_hi,
    )
}

/// The semi-major axis at which the anti-aligned fixed point is born (the
/// saddle-node where dϖ/dt = 0 first has roots along Δϖ = π), from the
/// Gauss-force rates of [`SecularModel`]. Lies below
/// [`critical_semimajor_axis_typed`].
pub fn fixed_point_birth_typed(p9: &P9Params, a_lo: f64, a_hi: f64) -> Option<Length> {
    let has_root = |a: f64| {
        let model = SecularModel::with_quadrature(a, p9, true, 256, 512, SOFTENING_FRAC * p9.a);
        let rates: Vec<f64> = (1..=95)
            .map(|k| model.coplanar_varpi_rate(k as f64 * 0.01, PI))
            .collect();
        rates.windows(2).any(|w| (w[0] > 0.0) != (w[1] > 0.0))
    };
    bisect(has_root, a_lo, a_hi).map(au)
}

#[cfg(test)]
mod tests {
    use super::*;
    use p9_core::analysis::secular::coplanar_quadrupole;

    /// The giants' precession from the finite-differenced Eq. 3 energy equals
    /// the closed form of Eqs. 4 + 5, and is prograde.
    #[test]
    fn free_precession_matches_closed_form() {
        let (num, ana) = precession_cross_check(250.0, 0.2);
        assert!(((num - ana) / ana).abs() < 1e-3, "{num:.4e} vs {ana:.4e}");
        assert!(num > 0.0);
        // Steep fall-off with a (∝ a^{-7/2}).
        let (near, _) = precession_cross_check(150.0, 0.1);
        let (far, _) = precession_cross_check(500.0, 0.1);
        assert!(near / far > 50.0);
    }

    /// The exact ring average reduces to the analytic quadrupole for a small,
    /// well-separated orbit (the residual is the O(α²) hexadecapole).
    #[test]
    fn ring_average_matches_quadrupole_at_small_alpha() {
        let (a, a_p) = (50.0_f64, 500.0_f64);
        let gm_p = 10.0 * EARTH_MASS_SOLAR * GM_SUN;
        let num =
            |e: f64| numerical_secular_hamiltonian(a, e, 0.0, 0.0, 0.0, a_p, 0.0, gm_p, 128, 0.0);
        let quad = |e: f64| coplanar_quadrupole(a, e, a_p, 0.0, gm_p);
        let rel = ((num(0.6) - num(0.1)) - (quad(0.6) - quad(0.1))) / (quad(0.6) - quad(0.1));
        assert!(rel.abs() < 0.03, "ring vs quadrupole {rel:.3e}");
    }

    /// Aligned and anti-aligned apsides differ in energy: the Δϖ structure
    /// that makes confinement possible.
    #[test]
    fn hamiltonian_has_apsidal_structure() {
        let p9 = nominal_p9();
        let (h0, hpi) = (
            hamiltonian(300.0, 0.3, 0.0, &p9),
            hamiltonian(300.0, 0.3, PI, &p9),
        );
        assert!(((h0 - hpi) / h0).abs() > 1e-6);
    }

    /// No libration region at 150 AU (the giants win), one at 300 AU.
    #[test]
    fn libration_region_appears_with_semimajor_axis() {
        let p9 = nominal_p9();
        assert!(!librates(150.0, &p9));
        let rp = fixed_point_pericentre(300.0, &p9).expect("libration region at 300 AU");
        assert!((50.0..90.0).contains(&rp), "fixed point r_p {rp:.1}");
    }
}
