//! Fisher-matrix forecast over the nine parameters of Section 2.3.

use crate::cruise::{Cruise, Params, I_D9, I_DEC, I_GM9, I_RA, N_PARAMS};
use crate::reference::{PRIOR_D9_AU, PRIOR_M9_EARTH, PRIOR_WIDTH_SIGMA_0, SIGMA_0_M3_S2};
use nalgebra::{DMatrix, SMatrix};
use p9_core::analysis::thermal::C_LIGHT;
use p9_core::constants::{AU_M, DAY_S, EARTH_MASS_SOLAR, GM_SUN};

/// σ₀ of Section 2.3 in AU³/day².
pub const SIGMA_0: f64 = SIGMA_0_M3_S2 * (DAY_S * DAY_S) / (AU_M * AU_M * AU_M);

/// Range-rate error per observation for an Allan deviation `sigma_a` (m/s):
/// Δv_r = c Δy₂ with Σ = diag(σ_A²).
pub fn range_rate_noise(sigma_a: f64) -> f64 {
    C_LIGHT * sigma_a
}

/// Standard deviation of a flat distribution of full width `width`.
fn flat_sigma(width: f64) -> f64 {
    width / 12.0_f64.sqrt()
}

/// Gaussian stand-ins for the paper's flat priors: ±4σ₀ on each GM,
/// 1-10 Earth masses on GM₉ and 200-1000 AU on d₉. None on the angles.
pub fn prior_sigmas() -> [Option<f64>; N_PARAMS] {
    let gm = Some(flat_sigma(PRIOR_WIDTH_SIGMA_0 * SIGMA_0));
    let gm_earth = EARTH_MASS_SOLAR * GM_SUN;
    [
        gm,
        gm,
        gm,
        gm,
        gm,
        Some(flat_sigma((PRIOR_M9_EARTH.1 - PRIOR_M9_EARTH.0) * gm_earth)),
        Some(flat_sigma(PRIOR_D9_AU.1 - PRIOR_D9_AU.0)),
        None,
        None,
    ]
}

/// Central-difference steps: large enough that round-off in a 10 km/s
/// velocity is negligible against the change, small enough to stay linear.
fn steps(p: &Params) -> Params {
    let gm = 100.0 * SIGMA_0;
    [gm, gm, gm, gm, gm, 0.1 * p[I_GM9], 10.0, 0.01, 0.01]
}

/// Derivatives of the daily range-rate series with respect to each
/// parameter: `N_PARAMS` rows, one column per observation (m/s per unit).
pub fn sensitivities(cruise: &Cruise, p: &Params) -> DMatrix<f64> {
    let h = steps(p);
    let mut d = DMatrix::zeros(N_PARAMS, cruise.n_samples);
    for k in 0..N_PARAMS {
        let (mut up, mut down) = (*p, *p);
        up[k] += h[k];
        down[k] -= h[k];
        let (y_up, y_down) = (cruise.range_rates(&up), cruise.range_rates(&down));
        for (j, (a, b)) in y_up.iter().zip(&y_down).enumerate() {
            d[(k, j)] = (a - b) / (2.0 * h[k]);
        }
    }
    d
}

/// Marginal 1σ uncertainties of the nine parameters.
#[derive(Debug, Clone, Copy)]
pub struct Forecast {
    pub sigma: Params,
}

impl Forecast {
    /// Uncertainty of the right ascension (degrees of α, not of arc).
    pub fn delta_ra_deg(&self) -> f64 {
        self.sigma[I_RA].to_degrees()
    }

    /// Uncertainty of the declination (degrees).
    pub fn delta_dec_deg(&self) -> f64 {
        self.sigma[I_DEC].to_degrees()
    }

    /// The ±1σ box 2Δα × 2Δδ (deg²): the paper's "0.2 deg²" is this box for
    /// its k values, 4 × 0.15° × 0.36°.
    pub fn box_area_deg2(&self) -> f64 {
        4.0 * self.delta_ra_deg() * self.delta_dec_deg()
    }

    /// Uncertainty of GM `index` in units of σ₀.
    pub fn gm_in_sigma_0(&self, index: usize) -> f64 {
        self.sigma[index] / SIGMA_0
    }

    /// Uncertainty of the mass of Planet 9 (Earth masses).
    pub fn delta_mass_earth(&self) -> f64 {
        self.sigma[I_GM9] / (EARTH_MASS_SOLAR * GM_SUN)
    }

    /// Uncertainty of the distance of Planet 9 (AU).
    pub fn delta_distance_au(&self) -> f64 {
        self.sigma[I_D9]
    }
}

/// Fisher forecast from precomputed `sensitivities`, using every
/// `cadence_days`-th observation with range-rate error `noise_m_s`.
pub fn forecast(sens: &DMatrix<f64>, noise_m_s: f64, cadence_days: usize) -> Forecast {
    let mut fisher = SMatrix::<f64, N_PARAMS, N_PARAMS>::zeros();
    for j in (0..sens.ncols()).step_by(cadence_days) {
        let col = sens.column(j);
        for a in 0..N_PARAMS {
            for b in 0..N_PARAMS {
                fisher[(a, b)] += col[a] * col[b];
            }
        }
    }
    fisher /= noise_m_s * noise_m_s;
    for (k, prior) in prior_sigmas().iter().enumerate() {
        if let Some(s) = prior {
            fisher[(k, k)] += 1.0 / (s * s);
        }
    }
    // Scale to unit diagonal before inverting: the parameters span twenty
    // orders of magnitude.
    let scale: [f64; N_PARAMS] = std::array::from_fn(|k| fisher[(k, k)].sqrt());
    let scaled =
        SMatrix::<f64, N_PARAMS, N_PARAMS>::from_fn(|a, b| fisher[(a, b)] / (scale[a] * scale[b]));
    let cov = scaled
        .try_inverse()
        .expect("Fisher matrix with priors is invertible");
    Forecast {
        sigma: std::array::from_fn(|k| cov[(k, k)].sqrt() / scale[k]),
    }
}

/// Least-squares slope of ln y against ln x.
pub fn log_slope(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64;
    let (lx, ly): (Vec<f64>, Vec<f64>) = x.iter().zip(y).map(|(a, b)| (a.ln(), b.ln())).unzip();
    let (mx, my) = (lx.iter().sum::<f64>() / n, ly.iter().sum::<f64>() / n);
    let num: f64 = lx.iter().zip(&ly).map(|(a, b)| (a - mx) * (b - my)).sum();
    let den: f64 = lx.iter().map(|a| (a - mx).powi(2)).sum();
    num / den
}

/// Sensitivities at each of the paper's five sky positions, each with its
/// own cruise arc solved under that fiducial.
pub fn sky_sensitivities(model: crate::cruise::Model) -> Vec<DMatrix<f64>> {
    use crate::reference::{D9_AU, M9_EARTH, SKY_POSITIONS_DEG};
    SKY_POSITIONS_DEG
        .iter()
        .map(|&(ra, dec)| {
            let p = crate::cruise::fiducial_params(M9_EARTH, D9_AU, ra, dec);
            let cruise = Cruise::uranus_orbiter_and_probe(&p, model);
            sensitivities(&cruise, &p)
        })
        .collect()
}

/// (Δα, Δδ) in degrees averaged over the sky positions, as the paper
/// averages before fitting Eq. (5).
pub fn mean_localisation(sens: &[DMatrix<f64>], noise_m_s: f64, cadence_days: usize) -> (f64, f64) {
    let n = sens.len() as f64;
    let (ra, dec) = sens
        .iter()
        .map(|s| forecast(s, noise_m_s, cadence_days))
        .fold((0.0, 0.0), |acc, f| {
            (acc.0 + f.delta_ra_deg(), acc.1 + f.delta_dec_deg())
        });
    (ra / n, dec / n)
}
