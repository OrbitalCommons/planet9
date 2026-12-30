//! The observational target of Section 6.3 and the ranking statistic of
//! Section 6.4.
//!
//! The binned profiles (Eqs. 20-23) are the paper's fits to the free elements
//! of its N = 741 object sample (Siraj et al. 2025a free elements of the
//! Volk & Van Laerhoven 2024 classicals). That catalogue is not in this
//! repository, so the profiles enter as data, not as model output.

/// Centres of the five 1-AU semimajor-axis bins (Sec. 6.3), AU.
pub const BIN_CENTRES_AU: [f64; 5] = [42.5, 43.5, 44.5, 45.5, 46.5];
/// Inner edge of the belt (AU).
pub const BELT_INNER_AU: f64 = 42.0;
/// Outer edge of the belt (AU).
pub const BELT_OUTER_AU: f64 = 47.0;

/// Observed Rayleigh mode of the free eccentricity per bin (Eq. 20).
pub const SIGMA_E_OBS: [f64; 5] = [0.033, 0.041, 0.052, 0.070, 0.083];
/// Observed Rayleigh mode of the free inclination per bin, degrees (Eq. 21).
pub const SIGMA_I_OBS_DEG: [f64; 5] = [1.57, 1.46, 1.48, 1.52, 1.69];
/// Bootstrap 1σ uncertainty on [`SIGMA_E_OBS`] (Eq. 22).
pub const D_SIGMA_E_OBS: [f64; 5] = [0.0018, 0.0013, 0.0011, 0.0028, 0.0040];
/// Bootstrap 1σ uncertainty on [`SIGMA_I_OBS_DEG`], degrees (Eq. 23).
pub const D_SIGMA_I_OBS_DEG: [f64; 5] = [0.060, 0.042, 0.042, 0.078, 0.108];

/// Number of degrees of freedom of the χ²ν of Eq. (24).
pub const N_DOF: f64 = 10.0;

/// Maximum-likelihood Rayleigh mode σ of a sample: σ² = Σx²/(2N).
/// Returns `None` for an empty sample.
pub fn rayleigh_mode(xs: &[f64]) -> Option<f64> {
    if xs.is_empty() {
        return None;
    }
    let s2: f64 = xs.iter().map(|x| x * x).sum();
    Some((s2 / (2.0 * xs.len() as f64)).sqrt())
}

/// Index of the 1-AU bin holding semimajor axis `a`, if inside 42-47 AU.
pub fn bin_index(a: f64) -> Option<usize> {
    if (BELT_INNER_AU..BELT_OUTER_AU).contains(&a) {
        Some(((a - BELT_INNER_AU).floor() as usize).min(4))
    } else {
        None
    }
}

/// A binned simulated profile: Rayleigh modes and counts per bin.
#[derive(Debug, Clone, Copy)]
pub struct Profile {
    /// σe per bin.
    pub sigma_e: [f64; 5],
    /// σi per bin, degrees.
    pub sigma_i_deg: [f64; 5],
    /// Particles per bin.
    pub counts: [usize; 5],
}

impl Profile {
    /// Bin `(a, e, i_rad)` triples and fit Rayleigh modes per bin.
    pub fn from_elements(elems: &[(f64, f64, f64)]) -> Self {
        let mut es: [Vec<f64>; 5] = Default::default();
        let mut is: [Vec<f64>; 5] = Default::default();
        for &(a, e, i) in elems {
            if let Some(k) = bin_index(a) {
                es[k].push(e);
                is[k].push(i.to_degrees());
            }
        }
        let mut p = Profile {
            sigma_e: [0.0; 5],
            sigma_i_deg: [0.0; 5],
            counts: [0; 5],
        };
        for k in 0..5 {
            p.counts[k] = es[k].len();
            p.sigma_e[k] = rayleigh_mode(&es[k]).unwrap_or(0.0);
            p.sigma_i_deg[k] = rayleigh_mode(&is[k]).unwrap_or(0.0);
        }
        p
    }

    /// Eccentricity and inclination parts of the pooled χ²ν of Eq. (24),
    /// each divided by N_dof = 10, with the simulated error σ/√(2N) of the
    /// paper's footnote 1. Returns `(chi2_e, chi2_i)`; their sum is χ²ν.
    pub fn chi2_parts(&self) -> (f64, f64) {
        let mut ce = 0.0;
        let mut ci = 0.0;
        for k in 0..5 {
            let n = self.counts[k].max(1) as f64;
            let de_sim = self.sigma_e[k] / (2.0 * n).sqrt();
            let di_sim = self.sigma_i_deg[k] / (2.0 * n).sqrt();
            ce += (self.sigma_e[k] - SIGMA_E_OBS[k]).powi(2)
                / (D_SIGMA_E_OBS[k].powi(2) + de_sim.powi(2));
            ci += (self.sigma_i_deg[k] - SIGMA_I_OBS_DEG[k]).powi(2)
                / (D_SIGMA_I_OBS_DEG[k].powi(2) + di_sim.powi(2));
        }
        (ce / N_DOF, ci / N_DOF)
    }

    /// Pooled reduced χ² of Eq. (24).
    pub fn chi2_nu(&self) -> f64 {
        let (ce, ci) = self.chi2_parts();
        ce + ci
    }

    /// Outward growth of σe: outermost over innermost bin.
    pub fn sigma_e_rise(&self) -> f64 {
        self.sigma_e[4] / self.sigma_e[0]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn observed_profile_scores_zero() {
        let p = Profile {
            sigma_e: SIGMA_E_OBS,
            sigma_i_deg: SIGMA_I_OBS_DEG,
            counts: [1_000_000; 5],
        };
        assert!(p.chi2_nu() < 1e-12);
    }

    #[test]
    fn rayleigh_mode_of_constant_sample() {
        // x = σ√2 for every draw gives σ back.
        let xs = vec![0.05 * 2f64.sqrt(); 10];
        assert!((rayleigh_mode(&xs).unwrap() - 0.05).abs() < 1e-12);
    }
}
