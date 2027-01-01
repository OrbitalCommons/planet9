//! Close stellar encounters in the Sun's birth cluster (paper Sect. 2 and 5).
//!
//! The paper generates encounters with a common velocity dispersion
//! `<v> ~ 1 km/s`, drawing speeds from a Maxwell–Boltzmann distribution with
//! scale parameter `sqrt(2) <v>` (Sect. 2, "Cluster potential and cluster star
//! encounters"), and perturber masses from an IMF with mean `<M*> = 0.38 M_sun`.
//! The rate of encounters with minimum distance below `d` is
//!
//! ```text
//!   Gamma = eta * pi d^2 * < v (1 + 2 G (M_sun + M*) / (d v^2)) >
//!         = eta * pi d^2 * ( <v> + (2 G (M_sun + <M*>) / d) <1/v> )
//! ```
//!
//! (the focusing term is linear in `M*`, so the IMF average is exact with the
//! mean mass). For a Maxwellian with scale `a`, `<v> = 2 a sqrt(2/pi)` and
//! `<1/v> = sqrt(2/pi) / a`. The expected number of encounters over the
//! residence time `T` is `Gamma T`, so it depends on `eta` and `T` only through
//! `chi = eta T` (Sect. 5), and `P(at least one) = 1 - exp(-Gamma T)`.

use p9_core::constants::{GM_SUN, KMS_TO_AUDAY, PC_AU, YEAR_DAYS};
use std::f64::consts::{LN_2, PI};

/// Common velocity dispersion `<v>` of cluster stars, km/s (Sect. 2).
pub const MEAN_VELOCITY_KMS: f64 = 1.0;

/// Mean stellar mass `<M*>` (Kroupa 2001), M_sun (Sect. 2).
pub const MEAN_STELLAR_MASS_MSUN: f64 = 0.38;

/// Distance threshold for a "particularly close" encounter, au (Sect. 5).
pub const CLOSE_ENCOUNTER_AU: f64 = 200.0;

/// Nominal `chi = eta T` of the reference cluster, Myr pc^-3 (Sect. 5).
pub const NOMINAL_CHI_MYR_PC3: f64 = 1.0e4;

/// Maxwell–Boltzmann scale parameter `a = sqrt(2) <v>`, km/s (Sect. 2).
pub fn maxwell_scale_kms() -> f64 {
    std::f64::consts::SQRT_2 * MEAN_VELOCITY_KMS
}

/// 1 km/s expressed in pc/Myr.
pub fn kms_to_pc_per_myr() -> f64 {
    KMS_TO_AUDAY * YEAR_DAYS * 1.0e6 / PC_AU
}

/// Maxwell-averaged focused `<sigma v>` for minimum distance below `d_au`,
/// in pc^3 / Myr.
pub fn sigma_v_pc3_per_myr(d_au: f64) -> f64 {
    let a = maxwell_scale_kms();
    let mean_v = 2.0 * a * (2.0 / PI).sqrt();
    let mean_inv_v = (2.0 / PI).sqrt() / a;
    // 2 G (M_sun + <M*>) / d in (km/s)^2.
    let gm_kms2_au = GM_SUN / (KMS_TO_AUDAY * KMS_TO_AUDAY);
    let focus = 2.0 * gm_kms2_au * (1.0 + MEAN_STELLAR_MASS_MSUN) / d_au;
    let d_pc = d_au / PC_AU;
    PI * d_pc * d_pc * (mean_v + focus * mean_inv_v) * kms_to_pc_per_myr()
}

/// Expected number of encounters closer than `d_au` for a given `chi = eta T`.
pub fn expected_encounters(d_au: f64, chi_myr_pc3: f64) -> f64 {
    sigma_v_pc3_per_myr(d_au) * chi_myr_pc3
}

/// Probability of at least one encounter closer than `d_au`.
pub fn p_close_encounter(d_au: f64, chi_myr_pc3: f64) -> f64 {
    1.0 - (-expected_encounters(d_au, chi_myr_pc3)).exp()
}

/// Published chance of at least one encounter closer than 200 au in 10 Myr
/// at `chi = 10^4 Myr pc^-3`, from the paper's own random encounter
/// generation (Sect. 5: "This gives the probability of 25%").
pub const PUBLISHED_P_CLOSE: f64 = 0.25;

/// Published `chi` for a 50% or larger chance of an encounter closer than
/// 200 au, Myr pc^-3 (Sect. 5: "chi > 2.5 × 10^4 Myr pc^-3").
pub const PUBLISHED_CHI_EVEN_ODDS: f64 = 2.5e4;

/// `chi` needed for a 50% chance of an encounter closer than `d_au`.
pub fn chi_for_even_odds(d_au: f64) -> f64 {
    LN_2 / sigma_v_pc3_per_myr(d_au)
}

/// Mass of the Cluster2 closest-encounter star, M_sun (Sect. 3, Fig. 3).
pub const CLUSTER2_STAR_MASS_MSUN: f64 = 0.17;

/// Minimum distance of the Cluster2 closest encounter, au (Sect. 3, Fig. 3).
pub const CLUSTER2_STAR_D_AU: f64 = 175.0;

/// Time of the Cluster2 closest encounter, Myr (Fig. 3).
pub const CLUSTER2_STAR_T_MYR: f64 = 5.17;
