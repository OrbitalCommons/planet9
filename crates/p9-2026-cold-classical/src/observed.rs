//! The observational target of Section 6.3 and the ranking statistic of
//! Section 6.4, computed from the archived catalogue.
//!
//! `data/classicals.csv` holds the 1650 classicals of Volk & Van Laerhoven
//! (2024) with their semimajor axis (frame not stated; taken as
//! barycentric, the paper's cut; from the authors'
//! TNO-classifications table) and the free inclination and eccentricity of
//! Siraj, Chyba & Tremaine (2025, ApJL 994, L36, Table 1). Both sources are
//! CC-BY-4.0; `data/README.md` gives the URLs, checksums and the recipe
//! (`data/refresh.py`). The paper's sample (Sec. 6.3) is the objects with
//! free i < 4° and 42 ≤ a ≤ 47 AU. Its profiles (Eqs. 20-23) are the
//! maximum-likelihood Rayleigh modes in five 1-AU bins with 1σ errors from
//! 10³ bootstrap resamplings of each bin; [`observed_profile`] repeats that
//! here, and the χ²ν of Eq. (24) scores against it, not against the printed
//! numbers (which are kept in [`crate::published`] for the tests).

use std::sync::OnceLock;

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

/// Centres of the five 1-AU semimajor-axis bins (Sec. 6.3), AU.
pub const BIN_CENTRES_AU: [f64; 5] = [42.5, 43.5, 44.5, 45.5, 46.5];
/// Inner edge of the belt (AU).
pub const BELT_INNER_AU: f64 = 42.0;
/// Outer edge of the belt (AU).
pub const BELT_OUTER_AU: f64 = 47.0;
/// Free-inclination cut of the cold sample (degrees, Sec. 6.3).
pub const FREE_I_MAX_DEG: f64 = 4.0;
/// Bootstrap resamplings per bin (Sec. 6.3).
pub const N_BOOTSTRAP: usize = 1000;
/// Seed of the bootstrap (any fixed value; the paper's is not given).
pub const BOOTSTRAP_SEED: u64 = 2026;

/// Number of degrees of freedom of the χ²ν of Eq. (24).
pub const N_DOF: f64 = 10.0;

const CATALOGUE: &str = include_str!("../data/classicals.csv");

/// One row of the archived catalogue.
#[derive(Debug, Clone)]
pub struct Classical {
    /// Volk & Van Laerhoven designation (number or MPC packed provisional).
    pub des: String,
    /// Semimajor axis (AU), Volk & Van Laerhoven (taken as barycentric).
    pub a_au: f64,
    /// Free inclination (degrees), Siraj et al. 2025.
    pub free_i_deg: f64,
    /// Free eccentricity, Siraj et al. 2025.
    pub free_e: f64,
}

/// All 1650 classicals of the archived table.
pub fn classicals() -> Vec<Classical> {
    CATALOGUE
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            assert_eq!(f.len(), 5, "bad catalogue row {l}");
            let num = |s: &str| s.parse::<f64>().expect("numeric column");
            Classical {
                des: f[0].to_string(),
                a_au: num(f[2]),
                free_i_deg: num(f[3]),
                free_e: num(f[4]),
            }
        })
        .collect()
}

/// Whether `a` lies in the belt, 42 ≤ a ≤ 47 AU.
pub fn in_belt(a: f64) -> bool {
    (BELT_INNER_AU..=BELT_OUTER_AU).contains(&a)
}

/// The cold sample: free i < 4° and 42 ≤ a ≤ 47 AU (Sec. 6.3).
pub fn cold_sample() -> Vec<Classical> {
    classicals()
        .into_iter()
        .filter(|c| in_belt(c.a_au) && c.free_i_deg < FREE_I_MAX_DEG)
        .collect()
}

/// Maximum-likelihood Rayleigh mode σ of a sample: σ² = Σx²/(2N).
/// Returns `None` for an empty sample.
pub fn rayleigh_mode(xs: &[f64]) -> Option<f64> {
    if xs.is_empty() {
        return None;
    }
    let s2: f64 = xs.iter().map(|x| x * x).sum();
    Some((s2 / (2.0 * xs.len() as f64)).sqrt())
}

/// Index of the 1-AU bin holding semimajor axis `a`, if inside 42-47 AU
/// (a = 47 AU goes in the outermost bin).
pub fn bin_index(a: f64) -> Option<usize> {
    if in_belt(a) {
        Some(((a - BELT_INNER_AU).floor() as usize).min(4))
    } else {
        None
    }
}

/// Standard deviation of the Rayleigh mode over `n` bootstrap resamplings.
fn bootstrap_sigma(xs: &[f64], n: usize, rng: &mut StdRng) -> f64 {
    let modes: Vec<f64> = (0..n)
        .map(|_| {
            let s: Vec<f64> = (0..xs.len())
                .map(|_| xs[rng.gen_range(0..xs.len())])
                .collect();
            rayleigh_mode(&s).unwrap_or(0.0)
        })
        .collect();
    let m = modes.iter().sum::<f64>() / n as f64;
    (modes.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt()
}

/// The observed binned profile (Eqs. 20-23) with its sample counts.
#[derive(Debug, Clone, Copy)]
pub struct ObservedProfile {
    /// Objects per bin.
    pub counts: [usize; 5],
    /// σe per bin (Eq. 20).
    pub sigma_e: [f64; 5],
    /// σi per bin, degrees (Eq. 21).
    pub sigma_i_deg: [f64; 5],
    /// Bootstrap 1σ on σe (Eq. 22).
    pub d_sigma_e: [f64; 5],
    /// Bootstrap 1σ on σi, degrees (Eq. 23).
    pub d_sigma_i_deg: [f64; 5],
}

impl ObservedProfile {
    /// Bin a sample, fit Rayleigh modes and bootstrap their errors.
    pub fn from_sample(sample: &[Classical], n_boot: usize, seed: u64) -> Self {
        let mut es: [Vec<f64>; 5] = Default::default();
        let mut is: [Vec<f64>; 5] = Default::default();
        for c in sample {
            if let Some(k) = bin_index(c.a_au) {
                es[k].push(c.free_e);
                is[k].push(c.free_i_deg);
            }
        }
        let mut rng = StdRng::seed_from_u64(seed);
        let mut p = ObservedProfile {
            counts: [0; 5],
            sigma_e: [0.0; 5],
            sigma_i_deg: [0.0; 5],
            d_sigma_e: [0.0; 5],
            d_sigma_i_deg: [0.0; 5],
        };
        for k in 0..5 {
            p.counts[k] = es[k].len();
            p.sigma_e[k] = rayleigh_mode(&es[k]).expect("non-empty bin");
            p.sigma_i_deg[k] = rayleigh_mode(&is[k]).expect("non-empty bin");
            p.d_sigma_e[k] = bootstrap_sigma(&es[k], n_boot, &mut rng);
            p.d_sigma_i_deg[k] = bootstrap_sigma(&is[k], n_boot, &mut rng);
        }
        p
    }
}

/// The observed profile of the archived cold sample, computed once.
pub fn observed_profile() -> &'static ObservedProfile {
    static P: OnceLock<ObservedProfile> = OnceLock::new();
    P.get_or_init(|| ObservedProfile::from_sample(&cold_sample(), N_BOOTSTRAP, BOOTSTRAP_SEED))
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

    /// Eccentricity and inclination parts of the pooled χ²ν of Eq. (24)
    /// against the observed profile of the archived sample, each divided by
    /// N_dof = 10, with the simulated error σ/√(2N) of the paper's
    /// footnote 1. Returns `(chi2_e, chi2_i)`; their sum is χ²ν.
    pub fn chi2_parts(&self) -> (f64, f64) {
        let obs = observed_profile();
        let mut ce = 0.0;
        let mut ci = 0.0;
        for k in 0..5 {
            let n = self.counts[k].max(1) as f64;
            let de_sim = self.sigma_e[k] / (2.0 * n).sqrt();
            let di_sim = self.sigma_i_deg[k] / (2.0 * n).sqrt();
            ce += (self.sigma_e[k] - obs.sigma_e[k]).powi(2)
                / (obs.d_sigma_e[k].powi(2) + de_sim.powi(2));
            ci += (self.sigma_i_deg[k] - obs.sigma_i_deg[k]).powi(2)
                / (obs.d_sigma_i_deg[k].powi(2) + di_sim.powi(2));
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
        let obs = observed_profile();
        let p = Profile {
            sigma_e: obs.sigma_e,
            sigma_i_deg: obs.sigma_i_deg,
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

    #[test]
    fn catalogue_has_the_1650_classicals() {
        let all = classicals();
        assert_eq!(all.len(), 1650);
        assert!(all.iter().all(|c| c.free_e >= 0.0 && c.free_i_deg >= 0.0));
    }
}
