//! The analytic side of the paper: encounter counts (Eqs. 1–2, Table 1)
//! and the ejection cross section (Eqs. 5–10), averaged over the same
//! stellar population that the simulation draws.

use p9_core::constants::{GM_SUN, KMS_TO_AUDAY, YEAR_DAYS};

use crate::sampling::Population;
use crate::{AGE_YR, N_STAR_AU3, ROOT_TWO_MINUS_ONE};

/// Expected number of flybys passing within `d_au` of the Sun over the age
/// of the Solar System, N = n⋆ ⟨σ v⟩ t (Eqs. 1–2), with
/// σ = π d² (1 + 2G(M☉ + M⋆)/(d v²)) (geometric plus gravitational
/// focusing), averaged over the population:
/// ⟨σ v⟩ = π d² [⟨v⟩ + 2GM☉ (1 + ⟨M⋆⟩) ⟨1/v⟩ / d].
pub fn expected_flybys_within(d_au: f64, pop: &Population) -> f64 {
    let focus =
        2.0 * GM_SUN * (1.0 + pop.mass_moment(1.0)) * pop.speed_moment(-1) / KMS_TO_AUDAY / d_au;
    let sigma_v = std::f64::consts::PI * d_au * d_au * (pop.speed_moment(1) * KMS_TO_AUDAY + focus);
    N_STAR_AU3 * sigma_v * AGE_YR * YEAR_DAYS
}

/// Table 1 as the paper evaluates it: the geometric cross section only,
/// N = n⋆ π d² v t, for a single speed `v_kms`. The paper's column scales
/// exactly as d², so no focusing term was included.
pub fn geometric_flybys_within(d_au: f64, v_kms: f64) -> f64 {
    N_STAR_AU3 * std::f64::consts::PI * d_au * d_au * v_kms * KMS_TO_AUDAY * AGE_YR * YEAR_DAYS
}

/// The single speed (km/s) that makes [`geometric_flybys_within`] return
/// `n` flybys within `d_au`; for Table 1's column this is ≈ 50.6 km/s.
pub fn implied_speed_kms(d_au: f64, n: f64) -> f64 {
    n / geometric_flybys_within(d_au, 1.0)
}

/// Probability of at least one event when `n` are expected (Eq. 9).
pub fn p_at_least_one(n: f64) -> f64 {
    1.0 - (-n).exp()
}

/// Ejection encounter rate Γ = n⋆ ⟨σ v⟩ (per year) for the Eq. 7 cross
/// section σ = π (2GM⋆ / ((√2 − 1) v_orb v∞))², with v_orb the circular
/// speed at `a_au`. Since σ v ∝ M⋆² / v, the average is
/// π (2G / ((√2 − 1) v_orb))² ⟨M⋆²⟩ ⟨1/v⟩.
pub fn cross_section_rate_per_yr(a_au: f64, pop: &Population) -> f64 {
    let v_orb = (GM_SUN / a_au).sqrt();
    let k = 2.0 * GM_SUN / (ROOT_TWO_MINUS_ONE * v_orb);
    let mean_inv_v = pop.speed_moment(-1) / KMS_TO_AUDAY;
    let sigma_v = std::f64::consts::PI * k * k * pop.mass_moment(2.0) * mean_inv_v;
    N_STAR_AU3 * sigma_v * YEAR_DAYS
}
