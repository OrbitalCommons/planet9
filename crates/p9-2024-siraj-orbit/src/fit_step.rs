//! Check the final Gaussian-fitting step using the paper's published simulation
//! likelihoods. This does NOT regenerate the simulated likelihoods, and is not
//! the independently graded mass estimate. Weighted moments of the 58 plausible
//! Table 2 rows recover the printed means/covariance; a least-squares quadratic
//! fit to log likelihoods is a different operation.
use nalgebra::{Matrix4, Vector4};
use serde::{Deserialize, Serialize};

use crate::tables::{table2, SimulatedPlanet};

/// Section IV's reported mean squared residual in base-10 log likelihood.
pub const PUBLISHED_MSE: f64 = 0.39;
/// The reported residual after excluding the largest residual (not re-fitting).
pub const PUBLISHED_MSE_WITHOUT_WORST: f64 = 0.28;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FitStepCheck {
    pub n_simulations: usize,
    /// Coordinates: mass in Earth masses, semimajor axis AU, e, inclination deg.
    pub mean: [f64; 4],
    /// Widths of the fitted distribution, NOT errors of the weighted mean.
    pub sigma: [f64; 4],
    pub covariance: [[f64; 4]; 4],
    pub log10_offset: f64,
    pub mse_log10: f64,
    pub mse_without_worst: f64,
    pub worst_simulation: u32,
    pub sim_ids: Vec<u32>,
    pub points: Vec<[f64; 4]>,
    pub normalized_weights: Vec<f64>,
}

/// Weighted Gaussian maximum likelihood for a discrete point distribution.
/// Weights are proportional to 10^l10, normalized stably by subtracting max(l10).
/// This matches the paper's printed fit; it must not be interpreted as an
/// independent dynamical inference or an integration over a uniform grid.
pub fn check_published_fit() -> FitStepCheck {
    let rows: Vec<SimulatedPlanet> = table2().into_iter().filter(|r| !r.implausible).collect();
    let points: Vec<Vector4<f64>> = rows
        .iter()
        .map(|r| Vector4::new(r.mass_earth, r.a_p, r.e_p, r.i_p_deg))
        .collect();
    let peak = rows.iter().map(|r| r.l10).fold(f64::NEG_INFINITY, f64::max);
    let mut weights: Vec<f64> = rows.iter().map(|r| 10_f64.powf(r.l10 - peak)).collect();
    let total: f64 = weights.iter().sum();
    for w in &mut weights {
        *w /= total;
    }
    let mean = points
        .iter()
        .zip(&weights)
        .fold(Vector4::zeros(), |s, (p, w)| s + p * *w);
    let covariance = points
        .iter()
        .zip(&weights)
        .fold(Matrix4::zeros(), |s, (p, w)| {
            let d = p - mean;
            s + (d * d.transpose()) * *w
        });
    let precision = covariance
        .cholesky()
        .expect("fit covariance must be positive definite")
        .inverse();
    let shape: Vec<_> = points
        .iter()
        .map(|p| {
            let d = p - mean;
            -0.5 * d.dot(&(precision * d)) / std::f64::consts::LN_10
        })
        .collect();
    // Fit only an additive normalization to compare predicted and printed l10.
    // The probability-density normalization is irrelevant to relative likelihoods.
    let offset = rows.iter().zip(&shape).map(|(r, s)| r.l10 - s).sum::<f64>() / rows.len() as f64;
    let residuals: Vec<_> = rows
        .iter()
        .zip(&shape)
        .map(|(r, s)| (r.l10 - offset - s).powi(2))
        .collect();
    let worst = residuals
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .unwrap()
        .0;
    let sum: f64 = residuals.iter().sum();
    FitStepCheck {
        n_simulations: rows.len(),
        mean: mean.into(),
        sigma: std::array::from_fn(|i| covariance[(i, i)].sqrt()),
        covariance: std::array::from_fn(|i| std::array::from_fn(|j| covariance[(i, j)])),
        log10_offset: offset,
        mse_log10: sum / rows.len() as f64,
        mse_without_worst: (sum - residuals[worst]) / (rows.len() - 1) as f64,
        worst_simulation: rows[worst].sim_id,
        sim_ids: rows.iter().map(|r| r.sim_id).collect(),
        points: points.into_iter().map(Into::into).collect(),
        normalized_weights: weights,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::SIRAJ_2024_COVARIANCE;
    use p9_core::data::ephemeris_constraint::{
        SIRAJ_2024_A_AU, SIRAJ_2024_E, SIRAJ_2024_I_DEG, SIRAJ_2024_MASS_EARTH,
    };
    #[test]
    fn recovers_printed_fit_at_its_rounding_precision() {
        let f = check_published_fit();
        assert_eq!(f.n_simulations, 58);
        assert!(!f.sim_ids.contains(&217));
        let printed = [
            SIRAJ_2024_MASS_EARTH,
            SIRAJ_2024_A_AU,
            SIRAJ_2024_E,
            SIRAJ_2024_I_DEG,
        ];
        let half_unit = [0.05, 5., 0.005, 0.05];
        for j in 0..4 {
            assert!(
                (f.mean[j] - printed[j]).abs() < half_unit[j],
                "coordinate{j}: {:?}",
                f.mean
            );
        }
        // Half of the last printed digit in each covariance entry (Section IV).
        let precision = [
            [0.05, 0.5, 0.005, 0.05],
            [0.5, 5., 0.05, 0.5],
            [0.005, 0.05, 0.0005, 0.005],
            [0.05, 0.5, 0.005, 0.5],
        ];
        for (i, row) in precision.iter().enumerate() {
            for (j, &tol) in row.iter().enumerate() {
                assert!(
                    (f.covariance[i][j] - SIRAJ_2024_COVARIANCE[i][j]).abs() < tol,
                    "covariance{i},{j}"
                );
            }
        }
        assert!((f.normalized_weights.iter().sum::<f64>() - 1.).abs() < 1e-12);
    }
    #[test]
    fn residual_check_keeps_the_rounding_difference_visible() {
        let f = check_published_fit();
        assert!((f.mse_log10 - 0.38071976587833595).abs() < 1e-10);
        assert!((f.mse_without_worst - 0.28053532142418985).abs() < 1e-10);
        assert_eq!(f.worst_simulation, 237);
        // Does not round to the paper's .39: retain the actual residual.
        assert!((f.mse_log10 - PUBLISHED_MSE).abs() > 0.005);
    }
}
