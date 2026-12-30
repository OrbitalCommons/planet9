//! Whitmire (2015), Periodic mass extinctions and the Planet X model
//! reconsidered, arXiv:1510.03097v4, https://arxiv.org/abs/1510.03097.
//!
//! Eqs.6-7 invert the giant-planet quadrupole precession period (54 Myr) to
//! obtain a. Section 3 reports e=0.5, i=25/35 deg -> a=108/100 AU,
//! q=54/50 AU, Q=162/150 AU; e=0.2/0.1, i=25 -> a=93.5/91.6 AU.
//! We independently compute C=sum(m_j*a_j^2) from core J2000 giant-planet
//! masses/states rather than inserting the rounded published C=0.116.
//! Eq.5 as printed has a factor-four inconsistency with Eqs.6-7; this model
//! follows Eqs.6-7 and the standard ring quadrupole argument-of-perihelion rate.
//! No geological data or comet shower is simulated, and agreement here is
//! not evidence for periodic extinctions or the proposed causal mechanism.
use p9_core::constants::{DEG2RAD, GM_SUN};
use p9_core::initial_conditions::planets::giant_planets_j2000;
/// Axisymmetric ring quadrupole in solar-mass AU^2; a derived by vis-viva.
pub fn giant_quadrupole() -> f64 {
    giant_planets_j2000()
        .iter()
        .map(|p| {
            let a = (2.0 / p.state.pos.norm() - p.state.vel.norm_squared() / GM_SUN).recip();
            p.mass * a * a
        })
        .sum()
}
pub fn semimajor_axis_au(period_years: f64, e: f64, i_deg: f64) -> f64 {
    let term = 3.0 + 5.0 * (2.0 * i_deg * DEG2RAD).cos();
    assert!(period_years > 0.0 && (0.0..1.0).contains(&e) && term > 0.0);
    (3.0 * giant_quadrupole() * period_years * term / (16.0 * (1.0 - e * e).powi(2)))
        .powf(2.0 / 7.0)
}
/// Nodes are crossed twice per full argument-of-perihelion precession cycle.
pub fn node_crossing_interval_years(a: f64, e: f64, i_deg: f64) -> f64 {
    8.0 * (1.0 - e * e).powi(2) * a.powf(3.5)
        / (3.0 * giant_quadrupole() * (3.0 + 5.0 * (2.0 * i_deg * DEG2RAD).cos()))
}
