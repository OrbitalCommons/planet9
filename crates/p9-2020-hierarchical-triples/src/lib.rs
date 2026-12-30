//! Reproduction of Bhaskar, Li, Hadden, Payne & Holman (2020), "Mildly
//! Hierarchical Triple Dynamics and Applications to the Outer Solar System"
//! (arXiv:2008.04335, v3).
//!
//! # The paper
//!
//! Secular dynamics of a test particle in a three-body system whose
//! semi-major-axis ratio `α = a₁/a₂` is not small (0.1–0.5 inside, 2–10
//! outside), computed by numerically averaging `1/Δ` over both orbits instead
//! of expanding in `α`. §3 finds the perturber mass below which the double
//! average (DA) tracks N-body; §§4–5 map resonances and `e`/`i` excitation
//! with surfaces of section; §6 applies this to extreme TNOs under Planet Nine
//! (Table 1 grid of 448 MERCURY runs, 4 Gyr) and finds that coplanar, polar
//! and retrograde Planet Nines can all cluster eTNO pericentres.
//!
//! # Headline numbers reproduced
//!
//! Circular outer perturber, test particle starting at `e₁ = 0`:
//!
//! 1. **Critical mass at `α ≈ 0.1`**: `∼10^-1.5 m` (§3, text after Eqn 16;
//!    §7 gives `m₂/m ∼ 0.05`). Ours, from Eqn 16 at `i₀ = 75°`, `C = 0.01`:
//!    `10^-1.40` ([`critical::critical_mass_eqn16`]).
//! 2. **Critical mass at `α ≈ 0.5`**: `∼10^-3.5 m` (§3, §7). Ours (Eqn 16):
//!    `10^-2.45`, a factor ≈ 11 higher. Not reproduced, and not expected to be:
//!    the published value is the N-body threshold of Figs 3–4, and the paper
//!    states Eqn 16 holds only for `α ≲ 0.3` because the 1:5, 1:4, 1:3 mean
//!    motion resonances dominate beyond (§3, Fig 4 caption).
//! 3. **DA maximum eccentricity vs `α`** at `i₀ = 60°` (Fig 7, yellow dashed;
//!    values read off the figure: 0.766, 0.774, 0.786, 0.801, 0.818 at
//!    `α` = 0.1…0.5) and at `i₀ = 75°` (Fig 3, blue points: 0.943, 0.948,
//!    0.9555 at `α` = 0.1, 0.3, 0.5). Ours from the exact ring average agree
//!    to ≤ 0.001 ([`emax::emax_double_averaged`]).
//! 4. **The α⁸ semi-analytical `e_max` overshoots past `α ≈ 0.35`** (Fig 7
//!    caption, §5). Ours: n=8 minus DA is ≤ 5×10⁻⁴ up to `α = 0.35` and
//!    0.006 at `α = 0.5` (`i₀ = 60°`); at `i₀ = 75°, α = 0.5` the n=8 value
//!    0.9574 matches the cyan low-mass plateau of Fig 3 (≈ 0.957).
//! 5. **Quadrupole `e_max = √(1 − 5/3 cos² i₀)` accurate only for
//!    `α < 0.05`** (§5): DA departs from it by 7×10⁻⁴ at `α = 0.05` and
//!    2.7×10⁻³ at `α = 0.1` (`i₀ = 60°`).
//! 6. **Kozai timescale `t_K ∼ 10 Myr`** for a 30 M⊕ Planet Nine at
//!    `a₉ ∼ 300 au` acting on an eTNO at 250 au (§6, discussion of Fig 13;
//!    Eqn 6). The paper does not state `e₉`; over Table 1's `e₉ ∈ {0.2…0.8}`
//!    Eqn 6 gives 71–16 Myr, and 16 Myr for the most eccentric case
//!    ([`kozai::kozai_timescale_yr`]).
//!
//! # Model and simplifications
//!
//! - DA `e_max` from energy conservation with `j_z` conserved (Eqn 12 with
//!   `ε_SA = 0`), the Hamiltonian being p9-core's Gauss-ring average
//!   (`numerical_secular_hamiltonian`, exact for a circular ring) or the
//!   interior Legendre series truncated at `α^n` ([`emax`]). The paper
//!   integrates the equations of motion (Eqn 5) instead; for a circular
//!   perturber the problem is integrable and the two coincide.
//! - Critical mass: Eqn 16 and the unlinearised Eqns 13–15 ([`critical`]).
//!   No N-body: the published `α ≈ 0.5` threshold (item 2) is an N-body
//!   result that this crate does not attempt.
//! - Not reproduced: the eccentric-perturber maps (Figs 8–10), surfaces of
//!   section (Figs 5–6, 11) and the §6 N-body ensemble (Fig 12 fit
//!   `μ = 177.7°, κ = 0.321, σ = 23.70°`; association rules; Fig 13). The
//!   observed-sample statistic "19 eTNOs with ⟨β_obs⟩ = 60°, ⟨i_obs⟩ = 18°"
//!   (§6, MPC at the time) needs that MPC snapshot, which p9-core does not
//!   carry.

pub mod critical;
pub mod emax;
pub mod kozai;

/// Published critical mass ratios `log10(m₂/m)` (§3, after Eqn 16).
pub const PUBLISHED_LOG_MCRIT_ALPHA_0_1: f64 = -1.5;
/// See [`PUBLISHED_LOG_MCRIT_ALPHA_0_1`]; N-body value at `α ≈ 0.5`.
pub const PUBLISHED_LOG_MCRIT_ALPHA_0_5: f64 = -3.5;
/// §7: "When the semi-major axes ratio is small α ∼ 0.1, the critical mass is
/// m₂/m ∼ 0.05".
pub const PUBLISHED_MCRIT_ALPHA_0_1_SEC7: f64 = 0.05;

/// Initial inclination of the Fig 3 / Eqn 16 runs (degrees).
pub const I0_FIG3_DEG: f64 = 75.0;
/// Initial inclination of the Fig 7 runs (degrees).
pub const I0_FIG7_DEG: f64 = 60.0;

/// DA `e_max` at `i₀ = 60°` read off Fig 7 (yellow dashed), `(α, e_max)`.
pub const FIG7_DA_EMAX: [(f64, f64); 5] = [
    (0.1, 0.766),
    (0.2, 0.774),
    (0.3, 0.786),
    (0.4, 0.801),
    (0.5, 0.818),
];
/// DA `e_max` at `i₀ = 75°` read off Fig 3 (blue secular points), `(α, e_max)`.
pub const FIG3_DA_EMAX: [(f64, f64); 3] = [(0.1, 0.943), (0.3, 0.948), (0.5, 0.9555)];
/// Low-mass plateau of the n=8 semi-analytical curve at `α = 0.5`, Fig 3 (cyan).
pub const FIG3_N8_EMAX_ALPHA_0_5: f64 = 0.957;

/// §6: `t_K ∼ 10 Myr` for a ∼30 M⊕ Planet Nine at `a₉ ∼ 300 au` (eTNO at 250 au).
pub const PUBLISHED_TK_YR: f64 = 1.0e7;
/// Planet Nine mass for [`PUBLISHED_TK_YR`] (Earth masses).
pub const TK_M9_EARTH: f64 = 30.0;
/// Planet Nine semi-major axis for [`PUBLISHED_TK_YR`] (au).
pub const TK_A9_AU: f64 = 300.0;
/// eTNO semi-major axis used for `t_K` in Fig 13 (au).
pub const TK_A_ETNO_AU: f64 = 250.0;
/// Table 1 Planet Nine eccentricities.
pub const TABLE1_E9: [f64; 4] = [0.2, 0.4, 0.6, 0.8];
