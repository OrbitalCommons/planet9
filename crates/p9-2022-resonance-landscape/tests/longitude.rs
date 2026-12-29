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

#[test]
#[ignore = "integrates 1500 Myr of clones: about 20 CPU-minutes"]
fn detections_vary_by_a_few_percent() {
    // Reduced from the paper's 300 clones and 40 Myr to 16 and 4 Myr, which is
    // not converged: this run gives 4.4% and 8.3%, close to the published 5%
    // and 9%, but 64 clones give 2.8% and 6.0%. So this checks only the size of
    // the effect, over a range that holds both runs.
    let phases: Vec<Vec<f64>> = TABLE_1
        .par_iter()
        .map(|t| phase_distribution(t, 16, 4e6))
        .collect();
    let (shared, shared_phases): (Vec<Tno>, Vec<Vec<f64>>) = TABLE_1
        .iter()
        .copied()
        .zip(phases.iter().cloned())
        .filter(|(t, _)| SHARED.contains(&t.name))
        .unzip();
    let varies = |objects: &[Tno], phases: &[Vec<f64>], epoch| {
        variation(&rebin(&varpi_distribution(objects, phases, epoch), 20))
    };
    let all = varies(&TABLE_1, &phases, Epoch::AtPerihelion);
    assert!((0.02..0.06).contains(&all), "{all}");
    let nine = varies(&shared, &shared_phases, Epoch::AtPerihelion);
    assert!((0.04..0.10).contains(&nine), "{nine}");
    // Read literally, the paper's M = psi + lambda_N - varpi gives far more.
    assert!(varies(&TABLE_1, &phases, Epoch::AsPublished) > 2.0 * all);
}
