//! Section 3.2: the localisation at the five sky positions of Fig. 3 and
//! the power laws of Eq. (5) fitted to their average.

use crate::cruise::{fiducial_params, Cruise, Model};
use crate::forecast::log_slope;
use crate::posterior::{sample, Chains, Problem, SamplerConfig};
use crate::reference::{D9_AU, M9_EARTH, SIGMA_A_CASSINI, SKY_POSITIONS_DEG};

/// Improvements of the Allan deviation over Cassini's probed in Fig. 4:
/// "the baseline ... and subsequently ... a factor of 3, 10 and 30".
pub const NOISE_FACTORS: [f64; 4] = [1.0, 3.0, 10.0, 30.0];
/// Data collection rates of Fig. 3 (days): daily, weekly, monthly.
pub const CADENCES_DAYS: [usize; 3] = [1, 7, 30];

/// Posterior for the fiducial Planet 9 towards (`ra_deg`, `dec_deg`), with
/// the noise-free ground truth of Eq. (4).
pub fn localise(
    ra_deg: f64,
    dec_deg: f64,
    sigma_a: f64,
    cadence_days: usize,
    config: &SamplerConfig,
) -> Chains {
    let truth = fiducial_params(M9_EARTH, D9_AU, ra_deg, dec_deg);
    let cruise = Cruise::uranus_orbiter_and_probe(&truth, Model::Direct);
    sample(
        &Problem::new(cruise, truth, sigma_a, cadence_days, None),
        config,
    )
}

/// Posterior widths averaged over the five sky positions, as the paper
/// averages before fitting Eq. (5).
#[derive(Debug, Clone, Copy)]
pub struct MeanWidths {
    pub delta_ra_deg: f64,
    pub delta_dec_deg: f64,
    /// Largest Gelman-Rubin statistic among the five runs.
    pub worst_r_hat: f64,
    /// Whether every run met the threshold.
    pub converged: bool,
}

impl MeanWidths {
    /// The ±1σ box 2Δα × 2Δδ (deg²): the paper's "0.2 deg²" is this box for
    /// its own k values, 4 × 0.15° × 0.36°.
    pub fn box_area_deg2(&self) -> f64 {
        4.0 * self.delta_ra_deg * self.delta_dec_deg
    }
}

/// Run the five sky positions at one noise level and cadence.
pub fn mean_widths(sigma_a: f64, cadence_days: usize, config: &SamplerConfig) -> MeanWidths {
    let runs: Vec<Chains> = SKY_POSITIONS_DEG
        .iter()
        .map(|&(ra, dec)| localise(ra, dec, sigma_a, cadence_days, config))
        .collect();
    let n = runs.len() as f64;
    MeanWidths {
        delta_ra_deg: runs.iter().map(Chains::delta_ra_deg).sum::<f64>() / n,
        delta_dec_deg: runs.iter().map(Chains::delta_dec_deg).sum::<f64>() / n,
        worst_r_hat: runs.iter().map(|c| c.r_hat).fold(0.0, f64::max),
        converged: runs.iter().all(|c| c.converged),
    }
}

/// Everything behind Eq. (5) and Fig. 4: thirty MCMC runs.
pub struct Eq5 {
    /// Daily data at each of [`NOISE_FACTORS`].
    pub by_noise: Vec<MeanWidths>,
    /// Cassini-era noise at each of [`CADENCES_DAYS`].
    pub by_cadence: Vec<MeanWidths>,
}

impl Eq5 {
    pub fn run(config: &SamplerConfig) -> Self {
        let by_noise: Vec<MeanWidths> = NOISE_FACTORS
            .iter()
            .map(|f| mean_widths(SIGMA_A_CASSINI / f, 1, config))
            .collect();
        let mut by_cadence = vec![by_noise[0]];
        by_cadence.extend(
            CADENCES_DAYS[1..]
                .iter()
                .map(|&c| mean_widths(SIGMA_A_CASSINI, c, config)),
        );
        Self {
            by_noise,
            by_cadence,
        }
    }

    /// k of Eq. (5) for (Δα, Δδ): the widths at the baseline (degrees).
    pub fn k(&self) -> (f64, f64) {
        (
            self.by_noise[0].delta_ra_deg,
            self.by_noise[0].delta_dec_deg,
        )
    }

    /// b₁ of Eq. (5) for (Δα, Δδ): the slope against the Allan deviation.
    pub fn b1(&self) -> (f64, f64) {
        let x: Vec<f64> = NOISE_FACTORS.iter().map(|f| 1.0 / f).collect();
        slopes(&x, &self.by_noise)
    }

    /// b₂ of Eq. (5) for (Δα, Δδ): the slope against the cadence.
    pub fn b2(&self) -> (f64, f64) {
        let x: Vec<f64> = CADENCES_DAYS.iter().map(|&c| c as f64).collect();
        slopes(&x, &self.by_cadence)
    }
}

fn slopes(x: &[f64], widths: &[MeanWidths]) -> (f64, f64) {
    let ra: Vec<f64> = widths.iter().map(|w| w.delta_ra_deg).collect();
    let dec: Vec<f64> = widths.iter().map(|w| w.delta_dec_deg).collect();
    (log_slope(x, &ra), log_slope(x, &dec))
}
