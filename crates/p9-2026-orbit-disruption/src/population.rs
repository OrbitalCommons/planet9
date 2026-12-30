//! The field-star population that passes the Sun: the R02 mass function of
//! Appendix E (Eq. E2) normalised to the main-sequence mass density of
//! Section 3.3, with one Maxwellian velocity dispersion.
//!
//! The paper draws masses and velocity dispersions per stellar type from the
//! H87, G01 and R02 tables (Heisler et al. 1987; García-Sánchez et al. 2001;
//! Reid et al. 2002). Those per-type tables are not printed in the paper, so
//! this crate uses the one population the paper specifies completely (R02's
//! slopes, mass range and normalisation) and replaces the per-type
//! dispersions by one σ fixed by the paper's standard-model rate through
//! Eq. (D1) with C = 1: Γ = √(8/π) π r² n σ = 13 Myr⁻¹ at r = 1 pc. The
//! encounters are then injected at the paper's simulated rate, 20.6 Myr⁻¹
//! (Section 3.3); the ratio is the incompleteness factor C ≈ 1.54 of
//! Appendix D, i.e. more stars at the same speeds.

use p9_core::constants::{KMS_TO_AUDAY, PC_AU};
use rand::Rng;
use std::f64::consts::PI;

/// Main-sequence mass density (M☉ pc⁻³), Section 3.3 and Appendix E.
pub const RHO_MS_MSUN_PC3: f64 = 0.036;

/// Lower mass limit of the R02 option (M☉), Section 3.3.
pub const M_MIN_SOLAR: f64 = 0.08;

/// Upper mass limit (M☉). Not stated in the paper; with dn/dm ∝ m^-4.8
/// above 1.1 M☉ the stars above 10 M☉ carry < 0.1% of the number density.
pub const M_MAX_SOLAR: f64 = 10.0;

/// Eq. (E2) break masses and slopes α (dn/dm = β m^-α).
pub const BREAKS_SOLAR: [f64; 4] = [M_MIN_SOLAR, 0.7, 1.1, M_MAX_SOLAR];
pub const SLOPES: [f64; 3] = [1.3, 2.8, 4.8];

/// Simulated R02/H87 encounter rate within r_max = 1 pc (Myr⁻¹), Section 3.3.
pub const GAMMA_1PC_R02_PER_MYR: f64 = 20.6;

/// Standard-model (H87) rate within 1 pc from Eq. (D1) with C = 1 (Myr⁻¹),
/// Section 3.3 and Appendix D. The paper's injection rate exceeds it by the
/// incompleteness factor C = 1.54 (more stars, not faster ones), so this is
/// the rate that fixes the velocity dispersion.
pub const GAMMA_1PC_STANDARD_PER_MYR: f64 = 13.0;

/// ∫ m^k · m^-α dm over [lo, hi].
fn power_integral(lo: f64, hi: f64, alpha: f64, k: f64) -> f64 {
    let p = k + 1.0 - alpha;
    if p.abs() < 1e-12 {
        (hi / lo).ln()
    } else {
        (hi.powf(p) - lo.powf(p)) / p
    }
}

/// Continuity coefficients β_j (unnormalised, β_0 = 1) of Eq. (E2).
fn segment_coefficients() -> [f64; 3] {
    let mut beta = [1.0; 3];
    for j in 1..3 {
        let m = BREAKS_SOLAR[j];
        beta[j] = beta[j - 1] * m.powf(SLOPES[j] - SLOPES[j - 1]);
    }
    beta
}

/// The R02 population normalised to [`RHO_MS_MSUN_PC3`].
#[derive(Debug, Clone, Copy)]
pub struct StellarPopulation {
    /// Number density of stars (pc⁻³).
    pub n_per_pc3: f64,
    /// Mean stellar mass (M☉).
    pub mean_mass_solar: f64,
    /// One-dimensional velocity dispersion of the Sun–star relative velocity
    /// (km/s), from Γ_σ = √(8/π) π r² n σ (Eq. D1, C = 1).
    pub sigma_kms: f64,
    /// Rate at which encounters are injected within 1 pc (Myr⁻¹).
    pub gamma_1pc_per_myr: f64,
    /// Number fraction in each Eq. (E2) segment (cumulative weights for
    /// sampling).
    segment_number: [f64; 3],
}

impl StellarPopulation {
    /// R02 normalised to 0.036 M☉ pc⁻³, with σ fixed by the Eq. (D1) rate
    /// `gamma_sigma_per_myr` (C = 1) and encounters injected at
    /// `gamma_1pc_per_myr`, both within 1 pc.
    pub fn r02(gamma_sigma_per_myr: f64, gamma_1pc_per_myr: f64) -> Self {
        let beta = segment_coefficients();
        let mut number = [0.0; 3];
        let mut mass = 0.0;
        for j in 0..3 {
            let (lo, hi) = (BREAKS_SOLAR[j], BREAKS_SOLAR[j + 1]);
            number[j] = beta[j] * power_integral(lo, hi, SLOPES[j], 0.0);
            mass += beta[j] * power_integral(lo, hi, SLOPES[j], 1.0);
        }
        let n_unnorm: f64 = number.iter().sum();
        let mean_mass = mass / n_unnorm;
        let n = RHO_MS_MSUN_PC3 / mean_mass;
        // Γ [Myr⁻¹] = √(8/π) π r² n σ with r = 1 pc, σ in pc/Myr.
        let pc_per_myr_per_kms = KMS_TO_AUDAY * 365.25e6 / PC_AU;
        let sigma_pc_myr = gamma_sigma_per_myr / ((8.0 / PI).sqrt() * PI * n);
        Self {
            n_per_pc3: n,
            mean_mass_solar: mean_mass,
            sigma_kms: sigma_pc_myr / pc_per_myr_per_kms,
            gamma_1pc_per_myr,
            segment_number: number.map(|x| x / n_unnorm),
        }
    }

    /// The paper's R02 option: σ from [`GAMMA_1PC_STANDARD_PER_MYR`],
    /// injection at [`GAMMA_1PC_R02_PER_MYR`].
    pub fn r02_paper() -> Self {
        Self::r02(GAMMA_1PC_STANDARD_PER_MYR, GAMMA_1PC_R02_PER_MYR)
    }

    /// Encounter rate with impact parameter below `b_au` (Myr⁻¹), the
    /// geometric r² scaling of Eq. (D1) (no gravitational focusing).
    pub fn rate_within_per_myr(&self, b_au: f64) -> f64 {
        self.gamma_1pc_per_myr * (b_au / PC_AU).powi(2)
    }

    /// Draw a stellar mass (M☉) from Eq. (E2).
    pub fn sample_mass<R: Rng>(&self, rng: &mut R) -> f64 {
        let u: f64 = rng.gen();
        let mut j = 0;
        let mut acc = self.segment_number[0];
        while u > acc && j < 2 {
            j += 1;
            acc += self.segment_number[j];
        }
        let (lo, hi, alpha) = (BREAKS_SOLAR[j], BREAKS_SOLAR[j + 1], SLOPES[j]);
        let p = 1.0 - alpha;
        let w: f64 = rng.gen();
        (lo.powf(p) + w * (hi.powf(p) - lo.powf(p))).powf(1.0 / p)
    }

    /// Draw the relative speed at infinity (km/s) of a star crossing the
    /// encounter sphere: flux-weighted Maxwellian, p(v) ∝ v³ exp(−v²/2σ²).
    pub fn sample_speed_kms<R: Rng>(&self, rng: &mut R) -> f64 {
        let u1: f64 = rng.gen::<f64>().max(1e-300);
        let u2: f64 = rng.gen::<f64>().max(1e-300);
        // v²/2σ² ~ Gamma(2, 1) = −ln(u1 u2).
        self.sigma_kms * (-2.0 * (u1 * u2).ln()).sqrt()
    }
}
