//! Kozai timescale (paper Eqn 6), used in §6 and Fig 13 to label Planet Nine
//! configurations by the dynamical time of an eTNO at `a = 250 au`.

use std::f64::consts::PI;

use p9_core::constants::{G_AU3_MSUN_DAY2, YEAR_DAYS};

/// `t_K = (m/m₂) (a₂/a₁)³ (1 − e₂²)^{3/2} P` in years, with `P` the inner
/// (test particle) orbital period about the central mass `m`. Masses in M☉,
/// lengths in au.
pub fn kozai_timescale_yr(m_central: f64, m2: f64, a1: f64, a2: f64, e2: f64) -> f64 {
    let period_days = 2.0 * PI * (a1.powi(3) / (G_AU3_MSUN_DAY2 * m_central)).sqrt();
    m_central / m2 * (a2 / a1).powi(3) * (1.0 - e2 * e2).powf(1.5) * period_days / YEAR_DAYS
}
