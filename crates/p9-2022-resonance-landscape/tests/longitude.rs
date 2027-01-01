//! Longitudes of perihelion of observable objects, Sec. 4.2 of Volk & Malhotra
//! (2022): the expected number varies by about 5% with longitude for all 23
//! objects and by about 9% for the 9 shared with Brown & Batygin (2021).

use approx::assert_relative_eq;
use p9_2022_resonance_landscape::integrate::phase_distribution;
use p9_2022_resonance_landscape::longitude::{
    half_asymmetry, rebin, variation, varpi_distribution, Epoch,
};
use p9_2022_resonance_landscape::sample::{Tno, SHARED, TABLE_1};
use rayon::prelude::*;

#[test]
fn uniform_phases_give_uniform_longitudes() {
    let flat = vec![vec![1.0 / 360.0; 360]; TABLE_1.len()];
    for epoch in [Epoch::AsPublished, Epoch::AtPerihelion] {
        let varpi = varpi_distribution(&TABLE_1, &flat, epoch);
        assert!(variation(&varpi) < 1e-9);
        assert!(half_asymmetry(&varpi).abs() < 1e-9);
    }
}

#[test]
fn neptune_motion_smears_a_sharp_phase() {
    // Every perihelion at psi = 90 deg. Taking Neptune's longitude today puts
    // all detections near 90 + 354 - 360 = 84 deg. In fact Neptune moves 2.2
    // deg/yr, so passages decades from now spread over a wide arc.
    let mut spike = vec![0.0; 360];
    spike[90] = 1.0;
    let share_near_84 = |epoch| {
        let varpi = varpi_distribution(&TABLE_1[13..14], std::slice::from_ref(&spike), epoch);
        varpi[74..95].iter().sum::<f64>() / varpi.iter().sum::<f64>()
    };
    assert!(share_near_84(Epoch::AsPublished) > 0.9);
    assert!(share_near_84(Epoch::AtPerihelion) < 0.5);
}

#[test]
fn rebin_conserves_the_total() {
    let bins: Vec<f64> = (0..360).map(f64::from).collect();
    let wide = rebin(&bins, 20);
    assert_eq!(wide.len(), 18);
    assert_relative_eq!(wide.iter().sum::<f64>(), bins.iter().sum::<f64>());
}

fn phase_distributions(clones: usize, span_yr: f64) -> Vec<Vec<f64>> {
    TABLE_1
        .par_iter()
        .map(|t| phase_distribution(t, clones, span_yr))
        .collect()
}

/// Variation over 20 degree bins for all 23 objects and for the 9 shared ones.
fn variations(phases: &[Vec<f64>], epoch: Epoch) -> (f64, f64) {
    let (shared, shared_phases): (Vec<Tno>, Vec<Vec<f64>>) = TABLE_1
        .iter()
        .copied()
        .zip(phases.iter().cloned())
        .filter(|(t, _)| SHARED.contains(&t.name))
        .unzip();
    let varies = |objects: &[Tno], phases: &[Vec<f64>]| {
        variation(&rebin(&varpi_distribution(objects, phases, epoch), 20))
    };
    (varies(&TABLE_1, phases), varies(&shared, &shared_phases))
}

#[test]
fn detections_vary_by_a_few_percent_reduced() {
    // 16 clones for 0.25 Myr give 6.5% and 7.9%. So short a span still
    // remembers the observed phases it starts from, and the value falls as the
    // span grows, so this checks only that the effect is a few percent.
    let (all, nine) = variations(&phase_distributions(16, 0.25e6), Epoch::AtPerihelion);
    assert!((0.02..0.12).contains(&all), "{all}");
    assert!((0.02..0.12).contains(&nine), "{nine}");
}

#[test]
#[ignore = "integrates 5900 Myr of clones: about 1.5 CPU-hours"]
fn variation_is_smaller_than_published() {
    // The paper's 300 clones, over 4 Myr instead of 40, give 3.1% and 6.8%:
    // 0.6 and 0.8 times the published ~5% and ~9%. This uses 64 clones, which
    // give 2.8% and 6.0%. The tolerance of 0.01 covers that difference, and
    // excludes the published values.
    let phases = phase_distributions(64, 4e6);
    let (all, nine) = variations(&phases, Epoch::AtPerihelion);
    assert_relative_eq!(all, 0.031, epsilon = 0.01);
    assert_relative_eq!(nine, 0.068, epsilon = 0.01);
    // Read literally, the paper's M = psi + lambda_N - varpi gives far more.
    assert!(variations(&phases, Epoch::AsPublished).0 > 2.0 * all);
}
