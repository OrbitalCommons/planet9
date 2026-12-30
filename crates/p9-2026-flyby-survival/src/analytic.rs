//! The analytic side of the paper: encounter counts (Eqs. 1–2, Table 1)
//! and the ejection cross section (Eqs. 5–10), averaged over the same
//! Salpeter masses and Rayleigh speeds that the simulation draws.

use p9_core::constants::{GM_SUN, KMS_TO_AUDAY, YEAR_DAYS};

use crate::sampling::{rayleigh_mean_inverse_speed, rayleigh_mean_speed, salpeter_moment};
use crate::{AGE_YR, N_STAR_AU3, ROOT_TWO_MINUS_ONE};

/// Expected number of flybys passing within `d_au` of the Sun over the age
/// of the Solar System, N = n⋆ ⟨σ v⟩ t (Eqs. 1–2), with
/// σ = π d² (1 + 2G(M☉ + M⋆)/(d v²)) (geometric plus gravitational
/// focusing), averaged over the Salpeter IMF and the Rayleigh speeds:
/// ⟨σ v⟩ = π d² [⟨v⟩ + 2GM☉ (1 + ⟨M⋆⟩) ⟨1/v⟩ / d].
pub fn expected_flybys_within(d_au: f64) -> f64 {
    let mean_v = rayleigh_mean_speed() * KMS_TO_AUDAY;
    let mean_inv_v = rayleigh_mean_inverse_speed() / KMS_TO_AUDAY;
    let focus = 2.0 * GM_SUN * (1.0 + salpeter_moment(1.0)) * mean_inv_v / d_au;
    let sigma_v = std::f64::consts::PI * d_au * d_au * (mean_v + focus);
    N_STAR_AU3 * sigma_v * AGE_YR * YEAR_DAYS
}

/// Probability of at least one event when `n` are expected (Eq. 9).
pub fn p_at_least_one(n: f64) -> f64 {
    1.0 - (-n).exp()
}

/// Ejection encounter rate Γ = n⋆ ⟨σ v⟩ (per year) for the Eq. 7 cross
/// section σ = π (2GM⋆ / ((√2 − 1) v_orb v∞))², with v_orb the circular
/// speed at `a_au`. Since σ v ∝ M⋆² / v, the average is
/// π (2G / ((√2 − 1) v_orb))² ⟨M⋆²⟩ ⟨1/v⟩.
pub fn cross_section_rate_per_yr(a_au: f64) -> f64 {
    let v_orb = (GM_SUN / a_au).sqrt();
    let k = 2.0 * GM_SUN / (ROOT_TWO_MINUS_ONE * v_orb);
    let mean_inv_v = rayleigh_mean_inverse_speed() / KMS_TO_AUDAY;
    let sigma_v = std::f64::consts::PI * k * k * salpeter_moment(2.0) * mean_inv_v;
    N_STAR_AU3 * sigma_v * YEAR_DAYS
}
