//! Brown (2017), Section IV: two-group circular gap and omega sign test.
//!
//! This computes the paper's statistic with the workspace's analytic selection
//! model. It does not reconstruct the 1,248-discovery selection catalogue.
use crate::bias_function::{angular_bias, detectable_fraction, BiasParams};
use p9_core::analysis::circular::{largest_two_circular_gaps, mean_resultant_length};
use p9_core::analysis::surveys::poisson_binomial_tail;
use p9_core::data::etno::Etno;
use rand::{Rng, SeedableRng};
use std::f64::consts::TAU;

/// Brown (2017), Sec IV: 1201/100000 trials, rounded headline 1.2%.
/// A subsequent sentence prints 1.0%; the abstract and trial count support 1.2%.
pub const PUBLISHED_P_GAP: f64 = 0.012;
/// Brown (2017), Sec IV: ten-object Rayleigh tail, a different statistic.
pub const PUBLISHED_P_RAYLEIGH: f64 = 0.022;
/// Brown (2017), Sec V: gap chance times independent omega hemisphere test.
pub const PUBLISHED_P_COMBINED: f64 = 0.00025;

/// Brown's two-group statistic: second-largest gap or half the largest,
/// whichever is larger. Unlike the Rayleigh statistic it accepts two groups.
pub fn two_group_gap(angles: &[f64]) -> Option<f64> {
    largest_two_circular_gaps(angles).map(|[first, second]| second.max(first / 2.))
}

/// Two-sided probability for at least this many arguments to fall in either
/// pre-specified hemisphere centred on zero or pi. This is not a fitted axis.
pub fn omega_sign_probability(omegas: &[f64]) -> f64 {
    assert!(!omegas.is_empty() && omegas.iter().all(|v| v.is_finite()));
    let positive = omegas.iter().filter(|v| v.cos() >= 0.).count();
    let majority = positive.max(omegas.len() - positive);
    (2. * poisson_binomial_tail(&vec![0.5; omegas.len()], majority as u32)).min(1.)
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct PaperGapResult {
    pub n_objects: usize,
    pub n_iterations: usize,
    pub observed_gap_deg: f64,
    pub observed_r: f64,
    pub gap_exceedances: usize,
    pub p_gap: f64,
    pub gap_mc_se: f64,
    pub rayleigh_exceedances: usize,
    pub p_rayleigh: f64,
    pub p_omega_sign: f64,
    /// Product assumes independent tests, as in the paper; not a joint MC tail.
    pub p_product: f64,
}

/// One longitude from the analytic bias at the parent's fixed argument, with
/// equal proposed sign mirrors. Acceptance weights the mirrors by visibility.
/// Returns None after 10,000 rejected proposals rather than hanging on a
/// zero-support selection. Invalid nonfinite/out-of-envelope weights panic.
pub fn draw_conditioned_varpi<R: Rng>(k: &Etno, params: &BiasParams, rng: &mut R) -> Option<f64> {
    for _ in 0..10_000 {
        let proposed = rng.gen::<f64>() * TAU;
        let omega = k.omega_deg.to_radians() * if rng.gen::<bool>() { 1. } else { -1. };
        let weight = angular_bias(proposed, omega, k.i_deg.to_radians(), params);
        assert!(weight.is_finite() && (0.0..=1.0).contains(&weight));
        if rng.gen::<f64>() < weight {
            return Some(proposed);
        }
    }
    None
}

/// Hold each parent's argument of perihelion fixed, allowing its sign mirror,
/// while randomizing longitude. The approximate brightness factor is constant
/// over orientation and cancels; it only gates whether the object is visible.
/// The actual paper's longitude PDFs also integrate discovery epochs and M;
/// the analytic model here does not supply that historical information.
pub fn paper_gap_test(
    kbos: &[Etno],
    n_iterations: usize,
    seed: u64,
    params: &BiasParams,
) -> PaperGapResult {
    assert!(!kbos.is_empty() && n_iterations > 0);
    let angles: Vec<_> = kbos.iter().map(|k| k.longitude_of_perihelion()).collect();
    let omegas: Vec<_> = kbos.iter().map(|k| k.omega_deg.to_radians()).collect();
    let gap = two_group_gap(&angles).expect("finite observed angles");
    let r = mean_resultant_length(&angles);
    for k in kbos {
        assert!(
            detectable_fraction(k.a, k.e, k.h_mag, params.limiting_mag) > 0.,
            "undetectable {}",
            k.name
        );
    }
    let mut rng = rand::rngs::StdRng::seed_from_u64(seed);
    let mut draw = vec![0.; kbos.len()];
    let (mut ng, mut nr) = (0, 0);
    for _ in 0..n_iterations {
        for (v, k) in draw.iter_mut().zip(kbos) {
            *v = draw_conditioned_varpi(k, params, &mut rng)
                .expect("selection has zero or negligible support");
        }
        ng += usize::from(two_group_gap(&draw).unwrap() >= gap);
        nr += usize::from(mean_resultant_length(&draw) >= r);
    }
    let pg = ng as f64 / n_iterations as f64;
    let po = omega_sign_probability(&omegas);
    PaperGapResult {
        n_objects: kbos.len(),
        n_iterations,
        observed_gap_deg: gap.to_degrees(),
        observed_r: r,
        gap_exceedances: ng,
        p_gap: pg,
        gap_mc_se: (pg * (1. - pg) / n_iterations as f64).sqrt(),
        rayleigh_exceedances: nr,
        p_rayleigh: nr as f64 / n_iterations as f64,
        p_omega_sign: po,
        p_product: pg * po,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kbo_sample::paper_sample_a230;
    #[test]
    fn gap_treats_two_groups_differently_from_rayleigh() {
        let a = [0., 0.1, TAU / 2., TAU / 2. + 0.1];
        assert!((two_group_gap(&a).unwrap() - (TAU / 2. - 0.1)).abs() < 1e-12);
        assert!(mean_resultant_length(&a) < 1e-12);
        assert_eq!(two_group_gap(&[]), None);
    }
    #[test]
    fn hemisphere_axis_is_fixed_and_two_sided() {
        assert!((omega_sign_probability(&[0., 0., 0., TAU / 2.]) - 0.625).abs() < 1e-12);
        assert_eq!(omega_sign_probability(&[0., TAU / 2.]), 1.);
    }
    #[test]
    fn zero_support_returns_instead_of_hanging() {
        let p = BiasParams {
            latitude_cutoff: 0.,
            latitude_penalty: 0.,
            ..BiasParams::default()
        };
        let mut rng = rand::rngs::StdRng::seed_from_u64(42);
        assert!(draw_conditioned_varpi(&paper_sample_a230()[0], &p, &mut rng).is_none());
    }
    /// Brown Sec IV reports 1.2% for the gap, not the Rayleigh tail. Our
    /// unretuned analytic mask remains higher beyond Monte Carlo uncertainty;
    /// this is a regression of the documented miss, not a widened match gate.
    #[test]
    fn conditioned_gap_model_still_misses_paper() {
        let r = paper_gap_test(&paper_sample_a230(), 1_000_000, 42, &BiasParams::default());
        assert_eq!(r.gap_exceedances, 13_248);
        assert_eq!(r.rayleigh_exceedances, 53_520);
        assert!(r.p_gap - 3. * r.gap_mc_se > PUBLISHED_P_GAP * 1.05);
        assert!((r.observed_gap_deg - 118.2).abs() < 1e-9);
        assert!((r.p_product - 0.000284625).abs() < 1e-12);
        println!("{r:?}");
    }
}
