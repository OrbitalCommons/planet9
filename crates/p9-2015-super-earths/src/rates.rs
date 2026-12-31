//! Collision cross-sections and collision outcomes for one pair of mass bins.
//!
//! Sources, since Kenyon & Bromley (2015) cite rather than print most of this:
//!
//! - Particle-in-a-box rate, A_ij = α_coll V_ij F_g,ij (r_i + r_j)² / (4 H a δa),
//!   with H = √2 (v_i² + v_j²)^(1/2)/Ω and V_ij² = h_i² + v_i² + h_j² + v_j²:
//!   Kenyon & Luu (1998, AJ 115, 2136) eqs. A10–A13; Kenyon & Bromley (2008)
//!   eq. 3.
//! - Dispersion-regime focusing factor (piecewise form of Spaute et al. 1991):
//!   Kenyon & Bromley (2012, AJ 143, 63) eq. 1, with β_coll from Kenyon & Luu
//!   (1998) eq. A15.
//! - Shear-regime (two-body) cross-sections of Greenberg et al. (1991): Kenyon
//!   & Luu (1998) eq. A17 = Kenyon & Bromley (2012) eq. 2, joined to the
//!   dispersion regime with the linear blend of Kenyon & Luu eqs. A19–A20.
//! - Collision energy, binding energy and ejected mass: eqs. 3, 4 and 6 of the
//!   2015 paper, with Q*_D evaluated at the radius of the merged object
//!   (Kenyon & Bromley 2008, text after eq. 5).

use crate::{q_star_d, RHO_P};

/// β_coll of Wetherill & Stewart (1993), Kenyon & Luu (1998) eq. A15, as a
/// function of the relative velocity in Hill units.
pub fn beta_coll(v_hill_units: f64) -> f64 {
    if v_hill_units > 2.0 {
        2.7
    } else if v_hill_units >= 1.0 {
        1.0 + 1.7 * (v_hill_units - 1.0)
    } else {
        1.0
    }
}

/// Dispersion-regime focusing factor, Kenyon & Bromley (2012) eq. 1. The
/// printed break "0.32" is a misprint for 0.032 (Kenyon & Luu 1998 eq. A18):
/// only 0.032 makes the three pieces continuous.
pub fn focusing_dispersion(v: f64, v_esc: f64, v_hill_units: f64) -> f64 {
    let x = v / v_esc;
    if x > 0.032 {
        1.0 + beta_coll(v_hill_units) / (x * x)
    } else if x > 0.01 {
        42.4042 * x.powf(-1.2)
    } else {
        10_651.453
    }
}

/// Geometry of one pair needed by the shear-regime cross-section.
#[derive(Clone, Copy, Debug)]
pub struct PairGeometry {
    /// Relative velocity V_ij (cm/s).
    pub v: f64,
    /// Relative vertical velocity (v_i² + v_j²)^(1/2) (cm/s).
    pub v_vert: f64,
    /// Mutual escape velocity (cm/s).
    pub v_esc: f64,
    /// Hill velocity Ω R_H of the pair (cm/s).
    pub v_hill: f64,
    /// Mutual Hill radius (cm).
    pub r_hill: f64,
    /// Tisserand radius a ((m_i + m_j)/M⊙)^(2/5) (cm).
    pub r_tiss: f64,
    /// Sum of the physical radii (cm).
    pub r_sum: f64,
    /// Scale height H (cm).
    pub scale_height: f64,
}

/// Shear-regime focusing factor of Greenberg et al. (1991), Kenyon & Luu
/// (1998) eq. A17, with V_T = 1.1 Ω Δa_T and Δa_T = 2.5 R_H.
pub fn focusing_shear(g: &PairGeometry) -> f64 {
    let v_t = 2.75 * g.v_hill;
    let f = 1.0 + (g.v_esc / v_t).powi(2);
    let common = (v_t / g.v) * (g.r_hill / g.r_tiss);
    let crit = 0.7 * (0.9 * (g.r_sum / g.r_hill).sqrt()).sin();
    if g.v_vert / g.v_hill < crit {
        0.5 * f.sqrt() * common * g.scale_height / g.r_sum
    } else {
        f * common
    }
}

/// Focusing factor with the Kenyon & Luu (1998) eqs. A19–A20 blend between
/// the dispersion and shear regimes.
pub fn focusing(g: &PairGeometry) -> f64 {
    let vh = g.v / g.v_hill;
    let x2b = if vh > 3.3 {
        0.0
    } else if vh > 1.3 {
        0.5 * (3.3 - vh)
    } else {
        1.0
    };
    let mut f = 0.0;
    if x2b < 1.0 {
        f += (1.0 - x2b) * focusing_dispersion(g.v, g.v_esc, vh);
    }
    if x2b > 0.0 {
        f += x2b * focusing_shear(g);
    }
    f
}

/// Radius (cm) of a body of mass `m` (g) at density `rho` (g cm⁻³).
pub fn radius_of(m: f64, rho: f64) -> f64 {
    (3.0 * m / (4.0 * std::f64::consts::PI * rho)).cbrt()
}

/// Fraction of the combined mass ejected as debris, eqs. 3, 4 and 6:
/// m_esc/(m₁+m₂) = 0.5 (Q_c/Q*_D)^b, capped at 1, with
/// Q_c = 0.5 μ (V² + v_esc²)/(m₁+m₂) and Q*_D at the merged radius.
pub fn ejected_fraction(m1: f64, m2: f64, v2: f64, v_esc2: f64, b: f64) -> f64 {
    let mc = m1 + m2;
    let qc = 0.5 * m1 * m2 * (v2 + v_esc2) / (mc * mc);
    let x = qc / q_star_d(radius_of(mc, RHO_P));
    let f = if b == 1.0 { 0.5 * x } else { 0.5 * x.powf(b) };
    f.min(1.0)
}

/// Fractions of the debris tail (the 0.8 m_esc left after the largest
/// fragment, m_L = 0.2 m_esc, is placed) that go into the bin holding the
/// largest fragment and each successively smaller bin, §3.3.
///
/// The paper says only that the debris follows n(r) ∝ r^(−q) below one object
/// of mass m_L and is placed "in successively smaller mass bins until (i) the
/// mass is exhausted or (ii) mass is placed in the smallest mass bin". We read
/// that as the cumulative count N(>r) = (r/r_L)^(1−q), i.e. exactly one object
/// at r_L, which makes the tail mass down to radius r
/// T(r) = m_L (q−1)/(4−q) [1 − (r/r_L)^(4−q)] (3 m_L ln(r_L/r) for q = 4); the
/// tail stops where T reaches 4 m_L. That gives a tail spanning a factor 25 in
/// radius for q = 3.5 and 1.6 for q = 5.5, in line with the paper's statement
/// that larger q concentrates debris in a narrower range of bins.
pub fn debris_tail_weights(q: f64, delta: f64) -> Vec<f64> {
    let tail = |x: f64| -> f64 {
        // Mass (in units of m_L) between radius ratio x = r/r_L and 1.
        if (q - 4.0).abs() < 1.0e-9 {
            -3.0 * x.ln()
        } else {
            (q - 1.0) / (4.0 - q) * (1.0 - x.powf(4.0 - q))
        }
    };
    let mut w = Vec::new();
    let mut upper = 0.0;
    for s in 0..100_000 {
        // Lower radius edge of bin (b − s), relative to r_L at the bin centre.
        let x = delta.powf(-(s as f64 + 0.5) / 3.0);
        let t = tail(x).min(4.0);
        w.push((t - upper) / 4.0);
        upper = t;
        if t >= 4.0 {
            break;
        }
    }
    w
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dispersion_factor_is_continuous() {
        let lo = focusing_dispersion(0.032 * (1.0 - 1e-9), 1.0, 10.0);
        let hi = focusing_dispersion(0.032 * (1.0 + 1e-9), 1.0, 10.0);
        assert!((lo / hi - 1.0).abs() < 1.0e-3);
        let lo = focusing_dispersion(0.01 * (1.0 - 1e-9), 1.0, 10.0);
        let hi = focusing_dispersion(0.01 * (1.0 + 1e-9), 1.0, 10.0);
        assert!((lo / hi - 1.0).abs() < 1.0e-3);
    }

    #[test]
    fn tail_weights_sum_to_one_and_narrow_with_q() {
        let d = 2.0_f64.powf(0.25);
        let mut last = usize::MAX;
        for q in [3.5, 4.0, 4.5, 5.0, 5.5] {
            let w = debris_tail_weights(q, d);
            assert!((w.iter().sum::<f64>() - 1.0).abs() < 1.0e-12);
            assert!(w.len() < last, "tail should narrow as q grows");
            last = w.len();
        }
    }
}
