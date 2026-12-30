//! Reproduction of Zeebe (2026), "Disruptions of Planet Nine's Orbit due to
//! Stellar Encounters" (arXiv:2612.02363; R. E. Zeebe, University of Hawaii).
//!
//! # The claim
//!
//! Direct N-body integrations of the outer planets, Pluto and P9 over
//! 4.4 Gyr with random passing field stars (orbitN, Wisdom–Holman in Jacobi
//! coordinates; four sets of 120 runs, one discarded, so N = 119) show P9's
//! a, e and I jumping abruptly at close stellar encounters (CEs). The
//! extreme Δa9 = a9(t) − a9(t0) across all runs are −196 AU and +1,748 AU
//! (Section 4); no P9 ejections occur (Section 4, Discussion). Appendix G
//! (Table 2) counts the CEs whose combined shift
//! δ = |Δa9| + a9|Δe9| + a9|ΔI9| exceeds 10% of the initial a9: 37% (G01,
//! a9 = 500 AU), 75% (G01-700), 49% (H87-700) and 52% (R02-700) per run over
//! 4.4 Gyr, and f*(0.5 Gyr) = 3.4%, 5.9%, 5.9%, 5.9% counting only the most
//! recent 0.5 Gyr. Appendix C finds that a possible HD 7977 flyby
//! (1.07 M☉, 26.8 km/s, b ≈ 3,900 AU) shifts a9 = 700 AU by a few AU, e9 by
//! ≲ 0.02 and I9 by ≲ 0.2°. Appendix D's Eq. (D1) gives Γ ≈ 13 Myr⁻¹
//! (standard model) and ≈ 20 Myr⁻¹ (Bailer-Jones et al. 2018) within 1 pc,
//! Γ ≈ 0.5 Gyr⁻¹ within 1000 AU (~25% chance in 500 Myr) and 0.0047 Gyr⁻¹
//! within 100 AU (~2.5 in 120 × 4.4 Gyr, Section 3.3). Table 1 lists six
//! example CEs with their impulse J = 2Gm/(vb).
//!
//! # What this crate computes
//!
//! Model outputs (Monte Carlo, not the paper's arithmetic):
//!
//! * [`population`] — field stars: the R02 mass function of Eq. (E2)
//!   (α = 1.3, 2.8, 4.8; breaks 0.7 and 1.1 M☉; m ≥ 0.08 M☉) normalised to
//!   0.036 M☉ pc⁻³ (Section 3.3), one Maxwellian σ set by the
//!   standard-model rate 13 Myr⁻¹ through Eq. (D1), encounters injected at
//!   the paper's 20.6 Myr⁻¹ within 1 pc with flux-weighted speeds.
//! * [`encounter`] — one flyby: exact Sun–star hyperbola, P9 as a test
//!   particle under Sun + star + indirect term, adaptive Dormand–Prince 5(4)
//!   from the star at distance D inbound to D outbound.
//! * [`ensemble`] — the Table 2 experiment: Poisson sequences of encounters
//!   with b < 10⁴ AU over 4.4 Gyr, P9 carrying its altered orbit forward,
//!   counting CEs with δ > 0.1 a9i, f, f*, ejections and the Δa9 extremes.
//! * [`hd7977`] — Appendix C with isotropic stellar directions (the Gaia
//!   direction relative to P9 is not printed), 12 P9 mean anomalies each.
//!
//! Bookkeeping checks (the paper's own one-line formulas on its printed
//! inputs): the Table 1 impulses and the Eq. (D1) r² scalings.
//!
//! # Simplifications
//!
//! * No giant planets, Pluto, GR or Galactic tide: P9 at a ≥ 500 AU and
//!   q ≥ 280 AU feels the planets only secularly, and that precession does not
//!   change the CE statistics for isotropic stars. Between encounters only
//!   P9's mean anomaly is redrawn.
//! * One stellar population (R02) with one σ in place of the per-type H87,
//!   G01 and R02 tables, which the paper cites but does not print. The
//!   a9 = 500 AU set is therefore compared with G01-500 using R02 stars.
//! * Encounters beyond b = 10⁴ AU are not simulated (all above-threshold CEs
//!   for P9 near its initial orbit have b ≲ 1,500 AU; only runs already
//!   kicked to a9 ≳ 5,000 AU find CEs near the cutoff).
//! * 1,190 runs per set (10 × the paper) to beat down our own Poisson noise;
//!   the paper's 119-run counts carry σ ≈ √n_CE / 119, which sets the
//!   tolerances.

pub mod encounter;
pub mod ensemble;
pub mod hd7977;
pub mod population;

/// Published numbers, with their location in arXiv:2612.02363.
pub mod reference {
    /// Runs per ensemble set after discarding R107 (Section 3.3, Table 2).
    pub const N_RUNS: usize = 119;
    /// Table 2 n_CE for G01-500, G01-700, H87-700, R02-700.
    pub const N_CE: [usize; 4] = [44, 89, 58, 62];
    /// Table 2 f(4.4 Gyr), same order.
    pub const F_SPAN: [f64; 4] = [0.37, 0.75, 0.49, 0.52];
    /// Table 2 f(0.5 Gyr), same order.
    pub const F_SCALED_RECENT: [f64; 4] = [0.042, 0.085, 0.055, 0.059];
    /// Table 2 f*(0.5 Gyr), same order.
    pub const F_STAR_RECENT: [f64; 4] = [0.034, 0.059, 0.059, 0.059];
    /// Extreme Δa9 over all runs (AU), Section 4.
    pub const DA9_MIN_AU: f64 = -196.0;
    pub const DA9_MAX_AU: f64 = 1748.0;
    /// P9 ejections found (Section 4, Discussion), over 4 × 119 runs.
    pub const N_EJECTED: usize = 0;
    /// Li & Adams (2016) ejection probability for a9 = 700 AU, e9 = 0.6
    /// as quoted in the Discussion.
    pub const P_EJECT_LI_ADAMS: f64 = 0.01;
    /// Appendix C bounds for HD 7977: Δa9 "a few AU" (taken as ≤ 10 AU),
    /// Δe9 ≲ 0.02, ΔI9 ≲ 0.2°.
    pub const HD7977_DA_AU: f64 = 10.0;
    pub const HD7977_DE: f64 = 0.02;
    pub const HD7977_DI_DEG: f64 = 0.2;
    /// Appendix D: Γ within 1 pc from Bailer-Jones et al. (2018) (Myr⁻¹),
    /// Γ within 1000 AU (Gyr⁻¹), chance in 500 Myr, Γ within 100 AU (Gyr⁻¹),
    /// expected count in 120 × 4.4 Gyr (Section 3.3).
    pub const GAMMA_1PC_BJ18_PER_MYR: f64 = 20.0;
    pub const GAMMA_1000AU_PER_GYR: f64 = 0.5;
    pub const P_1000AU_500MYR: f64 = 0.25;
    pub const GAMMA_100AU_PER_GYR: f64 = 0.0047;
    pub const N_100AU_ENSEMBLE: f64 = 2.5;
    /// Table 1 rows: (m [M☉], b [AU], v [km/s], J [m/s]).
    pub const TABLE1: [(f64, f64, f64, f64); 6] = [
        (0.47, 740.0, 18.2, 62.6),
        (0.65, 589.0, 96.1, 20.4),
        (0.11, 500.0, 15.0, 27.2),
        (0.26, 498.0, 14.6, 63.4),
        (0.63, 1016.0, 27.4, 39.8),
        (0.46, 317.0, 20.1, 127.9),
    ];
}
