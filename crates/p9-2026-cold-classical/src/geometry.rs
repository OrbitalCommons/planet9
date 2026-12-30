//! Closed-form encounter geometry of Sections 6.7-6.8. These are
//! bookkeeping checks of the paper's own formulas on its own inputs, not
//! model outputs.

use p9_core::constants::{EARTH_MASS_SOLAR, GM_SUN};

/// Eccentricity ceiling q_p/a − 1 above which a particle at `a` reaches the
/// planet's perihelion (Sec. 6.7).
pub fn ejection_ceiling(q_p: f64, a: f64) -> f64 {
    q_p / a - 1.0
}

/// Match-time scaling of Eq. (25), anchored at (`a_ref`, `t_ref`):
/// t ∝ a_p^{3/2} (2/q_p − 1/a_p).
pub fn match_time(a_p: f64, q_p: f64, a_ref: f64, t_ref: f64) -> f64 {
    let f = |a: f64| a.powf(1.5) * (2.0 / q_p - 1.0 / a);
    t_ref * f(a_p) / f(a_ref)
}

/// Maximum gravitational-focusing factor 1 + (v_esc/v_rel)² at the outer
/// edge `a` for a planet (m_p, a_p, q_p), with v_rel from Eq. (26) and
/// v_esc at r_min = q_p − a (Sec. 6.8).
pub fn focusing_factor(m_earth: f64, a_p: f64, q_p: f64, a: f64) -> f64 {
    let v_k = (GM_SUN / a).sqrt();
    let v_rel = v_k * ((a * (2.0 / q_p - 1.0 / a_p)).sqrt() - 1.0);
    let v_esc2 = 2.0 * m_earth * EARTH_MASS_SOLAR * GM_SUN / (q_p - a);
    1.0 + v_esc2 / (v_rel * v_rel)
}
