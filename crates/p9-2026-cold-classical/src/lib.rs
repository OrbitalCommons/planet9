//! Reproduction of Siraj, Chyba & Tremaine (2026), "Dynamical Excitation of
//! the Cold Classical Kuiper Belt" (arXiv:2612.08196).
//!
//! # The paper
//!
//! The cold classical Kuiper belt (42 ≤ a ≤ 47 AU, free i < 4°, N = 741
//! objects, Sec. 6.3) has Rayleigh-distributed free eccentricities and inclinations
//! with modes σe ≃ 0.05 and σi ≃ 1.7°, and σe grows outward by a factor
//! ≃ 2.5 while σi stays flat (abstract; Eqs. 20-21). Sections 2-5 show that
//! self-stirring, stirring by the hot classicals, primordial excitation and
//! Neptune's secular forcing all fall short (Table 1). Section 6 runs a
//! 2100-integration REBOUND grid of one extra planet (m_p, a_p, q_p, i_p)
//! stirring an 800-particle belt for 100 Myr and scores each snapshot
//! against the binned profiles with the reduced χ² of Eq. (24). The best
//! planet is (3 M⊕, 55 AU, 50 AU, 2°) with χ²ν = 3.02 at t = 59 Myr
//! (Sec. 6.5, Table 2).
//!
//! # Headline numbers and where they come from
//!
//! Model outputs (computed here from a model, then compared):
//!
//! | Quantity | Published | Where | Module |
//! |---|---|---|---|
//! | belt nodal rate B at 44.5 AU | ≈ −0.38″/yr | Sec. 5.2 | [`secular`] |
//! | Neptune's share B_n | ≈ −0.25″/yr | Sec. 5.2 | [`secular`] |
//! | Neptune eigenfrequency s8 | ≈ −0.69″/yr | Sec. 5.2 | [`secular`] |
//! | forced inclination for i_N = 1.8° | ≈ 1.4° | Sec. 5.2 | [`secular`] |
//! | residual disk's rate at the belt | ≈ −0.1″/yr | Sec. 5.2 | [`secular`] |
//! | cold-belt mass M_CC | ∼ 3 × 10⁻³ M⊕ | Sec. 2 | [`stirring`] |
//! | surface density Σ | ∼ 6 × 10⁻⁵ g cm⁻² | Eq. (6) | [`stirring`] |
//! | self-stirred i_rms, 4.5 Gyr | ∼ 0.03° | Sec. 2 | [`stirring`] |
//! | same, all mass in largest bin | ∼ 0.16° | Sec. 2 | [`stirring`] |
//! | hot-population i_rms, 4.5 Gyr | ∼ 0.05° | Eq. (9) | [`stirring`] |
//! | same without the five dwarf planets | ∼ 0.006° | Sec. 3 | [`stirring`] |
//! | best-fit planet χ²ν | 3.02 at t = 59 Myr | Sec. 6.5, Table 2 | [`nbody`] |
//! | outward σe rise, 46.5 vs 42.5 AU | ≃ 2.5 | abstract, Eq. (20) | [`nbody`] |
//! | belt kept at best-fit time | > 3/4 | Sec. 6.4 | [`nbody`] |
//!
//! Bookkeeping checks (the paper's own closed forms on its own inputs):
//! ejection ceiling q_p/a − 1 from 0.176 to 0.075 (Sec. 6.7); match time
//! 406 Myr at a_p = 150 AU from Eq. (25); focusing factor 2.7 at
//! a_p = 55 AU falling to ≈ 1 at 65 AU (Sec. 6.8); forced inclination
//! ≈ 0.1° with the residual disk, which uses the paper's
//! s_disk(Neptune) ≈ −4″/yr because the disk profile behind it is not given
//! (Sec. 5.2). These live in [`geometry`] and the tests.
//!
//! Observed sample (computed from the archived catalogue, [`observed`]):
//!
//! | Quantity | Published | Ours | Where |
//! |---|---|---|---|
//! | classicals at 42-47 AU | 1342 | 1345 | Sec. 1 |
//! | cold sample N (free i < 4°, 42-47 AU) | 741 | 742 | Sec. 6.3 |
//! | objects per bin | 125, 275, 221, 82, 38 | 125, 276, 221, 82, 38 | Sec. 6.3 |
//! | σe per bin | 0.033, 0.041, 0.052, 0.070, 0.083 | 0.03262, 0.04057, 0.05145, 0.06959, 0.08303 | Eq. (20) |
//! | σi per bin (°) | 1.57, 1.46, 1.48, 1.52, 1.69 | 1.565, 1.466, 1.483, 1.519, 1.686 | Eq. (21) |
//! | bootstrap δσe | 0.0018, 0.0013, 0.0011, 0.0028, 0.0040 | ratios 0.96-1.05 | Eq. (22) |
//! | bootstrap δσi (°) | 0.060, 0.042, 0.042, 0.078, 0.108 | ratios 0.98-1.04 | Eq. (23) |
//! | whole-sample σe, σi | ≃ 0.05, ≃ 1.7° | 0.0497, 1.51° | Sec. 1, Fig. 1 |
//!
//! The catalogue is the free-element Table 1 of Siraj, Chyba & Tremaine
//! (2025, ApJL 994, L36) joined to the semimajor axes (frame not stated,
//! taken as barycentric as in the paper's cut) of the
//! Volk & Van Laerhoven classification table (both CC-BY-4.0; see
//! `data/README.md`). The χ²ν of Eq. (24) scores against these computed
//! profiles and bootstrap errors, not against the printed Eqs. 20-23. The
//! sample has one object more than the paper's in the 43-44 AU bin; which
//! one the paper left out cannot be told from the public tables (they give
//! a to three decimals, and the paper does not say which a it cut on). The
//! whole-sample σi is the maximum-likelihood fit to the 4°-truncated sample;
//! the paper's "σi ≃ 1.7°" is the curve of its Fig. 1, and its Sec. 1 gives
//! the cold width as 1.5-1.7°.
//!
//! The catalogue cannot check the M_CC arithmetic. Table 1 of L36 and the
//! classification table carry no magnitudes or sizes, and 742 detected
//! objects are not a debiased population; M_CC is the integral of the
//! Kavelaars et al. (2021) size distribution (Eq. 4) with the paper's
//! albedo and density, none of which come from this sample. The 0.58
//! shortfall below stays as it was.
//!
//! # Models and simplifications
//!
//! - [`secular`]: classical Laplace-Lagrange (Murray & Dermott 1999) with
//!   the four giants' 4 × 4 nodal matrix and the p9-core Laplace
//!   coefficient. The residual-disk check assumes Σ ∝ 1/a and 15 M⊕ between
//!   20 and 30 AU (the paper gives 10-20 M⊕ but not a profile).
//! - [`stirring`]: the OSI02 Rayleigh-averaged viscous-stirring and
//!   dynamical-friction equations (Eqs. 1-2, Appendix A), with the
//!   Kavelaars et al. (2021) size distribution (Eqs. 4-5) in 14 log bins
//!   over 5-300 km, integrated for 4.5 Gyr from e = i = 10⁻⁴.
//! - [`nbody`]: the Sec. 6 experiment for the best-fit planet only, at
//!   reduced particle number by default. Jupiter and Saturn are averaged
//!   into a J2/J4 ring; Uranus, Neptune and the planet are integrated with
//!   the p9-core Wisdom-Holman map; particles entering a Hill sphere are
//!   removed instead of being followed through the encounter. The paper's
//!   2100-run grid and the seed-noise Monte Carlo are not repeated.
//!
//! Primordial excitation (Sec. 4, Eqs. 11-14) is a product of the paper's
//! quoted scale heights and is not reproduced.
//!
//! # Results (ours / published)
//!
//! - Laplace-Lagrange: B −0.375/−0.38, B_n −0.245/−0.25, s8 −0.681/−0.69,
//!   i_forced 1.44°/1.4°, disk rate at the belt −0.106/−0.1″/yr.
//! - M_CC 1.7 × 10⁻³/3 × 10⁻³ M⊕ (ratio 0.58) and Σ 3.3 × 10⁻⁵/6 × 10⁻⁵
//!   (0.55): integrating Eq. (4) with the quoted parameters gives about
//!   half the quoted mass, insensitive to the D range (1.83 × 10⁻³ M⊕ for
//!   0.1-3000 km). It is still inside Petit et al.'s 2 × 10⁻³ M⊕ × 3.
//! - Stirring: self 0.023°/0.03° (0.77), single bin 0.121°/0.16° (0.76),
//!   hot 0.041°/0.05° (0.82), hot without dwarfs 0.0059°/0.006° (0.99).
//!   The first three are low by about the fourth root of the mass ratio
//!   above, as Eq. (3) predicts.
//! - N-body, paper scale (2 × 800 particles, 100 Myr; ignored test):
//!   best χ²ν = 4.45 at t = 46 Myr against 3.02 at 59 Myr (ratio 1.47,
//!   inside the paper's 1σ seed band [1.96, 4.65] of Table 2); σe rises by
//!   1.79 from 42.5 to 46.5 AU against 2.5 (ratio 0.72); 40-60 Myr mean
//!   σe 0.050 (data 0.055) and σi 1.57° (data 1.54°); 81% of the belt bound
//!   at 60 Myr (paper: more than three-quarters). The outer-bin σe sits at
//!   0.89 of the ejection ceiling and the inner one at 0.21 of its ceiling,
//!   the shape the paper attributes to q_p ≈ 50 AU. Our σi is highest in
//!   the innermost bin (≈ 2°), where the paper's is flat. These are scored
//!   against the profiles computed from the archived catalogue (run of
//!   2026-12-31, 47 min on 3 threads); the earlier run scored against the
//!   printed Eqs. 20-23 gave 4.44 and data mean σe 0.056.

pub mod geometry;
pub mod nbody;
pub mod observed;
pub mod secular;
pub mod stirring;

/// Published numbers, quoted from the paper text.
pub mod published {
    /// Sec. 5.2: B, B_n, s8 (arcsec/yr), i_N and i_forced (deg).
    pub const B_ARCSEC_YR: f64 = -0.38;
    pub const B_N_ARCSEC_YR: f64 = -0.25;
    pub const S8_ARCSEC_YR: f64 = -0.69;
    pub const I_NEPTUNE_DEG: f64 = 1.8;
    pub const I_FORCED_DEG: f64 = 1.4;
    /// Sec. 5.2: residual disk adds ∼ −0.1″/yr at the belt, ≈ −4″/yr at
    /// Neptune, and the forced inclination falls to ≈ 0.1°.
    pub const S_DISK_BELT_ARCSEC_YR: f64 = -0.1;
    pub const S_DISK_NEPTUNE_ARCSEC_YR: f64 = -4.0;
    pub const I_FORCED_DISK_DEG: f64 = 0.1;
    /// Sec. 2 and Eq. (6).
    pub const M_CC_EARTH: f64 = 3e-3;
    pub const SIGMA_CGS: f64 = 6e-5;
    pub const I_SELF_DEG: f64 = 0.03;
    pub const I_SELF_SINGLE_BIN_DEG: f64 = 0.16;
    /// Eq. (9) and Sec. 3.
    pub const I_HOT_DEG: f64 = 0.05;
    pub const I_HOT_NO_DWARFS_DEG: f64 = 0.006;
    /// Sec. 6.5 / Table 2, rank 1.
    pub const CHI2_BEST: f64 = 3.02;
    pub const T_BEST_MYR: f64 = 59.0;
    /// Sec. 6.6: multiplicative 1σ seed-noise factor on χ²ν.
    pub const F_SIGMA: f64 = 1.54;
    /// Abstract / Eq. (20): σe(46.5)/σe(42.5).
    pub const SIGMA_E_RISE: f64 = 2.5;
    /// Sec. 6.4: best planets keep more than three-quarters of the belt.
    pub const BOUND_FRACTION_MIN: f64 = 0.75;
    /// Sec. 6.7: ejection ceiling at the inner edge and at 46.5 AU.
    pub const CEILING_INNER: f64 = 0.176;
    pub const CEILING_OUTER: f64 = 0.075;
    /// Sec. 6.8: Eq. (25) prediction at a_p = 150 AU (Myr).
    pub const T_MATCH_150_MYR: f64 = 406.0;
    /// Sec. 6.8: focusing factor at a_p = 55 AU.
    pub const FOCUSING_55: f64 = 2.7;

    /// Sec. 6.3: cold sample size and objects per 1-AU bin.
    pub const N_COLD: usize = 741;
    pub const BIN_COUNTS: [usize; 5] = [125, 275, 221, 82, 38];
    /// Sec. 1: classicals at 42-47 AU (before the inclination cut).
    pub const N_CLASSICAL_42_47: usize = 1342;
    /// Sec. 1 and Fig. 1: whole-sample Rayleigh modes, σe ≃ 0.05 and
    /// σi ≃ 1.7°; Sec. 1 gives the cold width as 1.5-1.7°.
    pub const SIGMA_E_ALL: f64 = 0.05;
    pub const SIGMA_I_ALL_DEG: f64 = 1.7;
    pub const SIGMA_I_COLD_RANGE_DEG: (f64, f64) = (1.5, 1.7);
    /// Eqs. (20)-(23): binned Rayleigh modes and bootstrap 1σ errors.
    pub const SIGMA_E_OBS: [f64; 5] = [0.033, 0.041, 0.052, 0.070, 0.083];
    pub const SIGMA_I_OBS_DEG: [f64; 5] = [1.57, 1.46, 1.48, 1.52, 1.69];
    pub const D_SIGMA_E_OBS: [f64; 5] = [0.0018, 0.0013, 0.0011, 0.0028, 0.0040];
    pub const D_SIGMA_I_OBS_DEG: [f64; 5] = [0.060, 0.042, 0.042, 0.078, 0.108];
}
