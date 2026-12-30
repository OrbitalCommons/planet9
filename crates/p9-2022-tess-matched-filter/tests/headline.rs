use p9_2022_tess_matched_filter::*;
#[test]
fn near_distance_shift() {
    assert_eq!(paper_displacement_px(50.0), 80.0);
}
#[test]
fn far_distance_shift() {
    assert_eq!(paper_displacement_px(800.0), 5.0);
}
#[test]
fn sedna_approximate_shift() {
    // Table 1 nominal pixel shifts: tolerate one pixel in this approximate law.
    assert!((paper_displacement_px(86.2) - 46.0).abs() < 1.0);
}
#[test]
fn bp519_approximate_shift() {
    // Approximate law neglects projection and orbital velocity; 2 pixels.
    assert!((paper_displacement_px(54.4) - 75.0).abs() < 2.0);
}
#[test]
fn tg422_discrepancy_is_reported() {
    // 108.696 versus Table 1's 94 px, ratio 1.1563: NOT within two pixels.
    // Assert the analytic model and preserve the miss; no fit to this object.
    assert!((paper_displacement_px(36.8) - 108.695652).abs() < 1e-6);
    assert!((paper_displacement_px(36.8) - 94.0).abs() > 2.0);
}
#[test]
fn synthetic_track_and_flux_recovery() {
    let f = template(64, 64, 12.0, 25.0);
    // Reproducible Box-Muller standard Gaussian draws (LCG seed fixed).
    let mut state = 42_u64;
    let mut uniform = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 11) as f64 + 0.5) / (1_u64 << 53) as f64
    };
    let data: Vec<f64> = f
        .iter()
        .map(|x| {
            let z = (-2.0 * uniform().ln()).sqrt() * (std::f64::consts::TAU * uniform()).cos();
            4.0 * x + z
        })
        .collect();
    let scores: Vec<_> = (20..=30)
        .map(|s| matched_flux(&data, &template(64, 64, 12.0, s as f64), 1.0))
        .collect();
    let best = scores
        .iter()
        .enumerate()
        .max_by(|a, b| a.1 .1.total_cmp(&b.1 .1))
        .unwrap();
    assert_eq!(best.0 + 20, 25);
    // Five formal flux errors; validation of this synthetic model, no paper claim.
    let error = 1.0 / f.iter().map(|x| x * x).sum::<f64>().sqrt();
    assert!((best.1 .0 - 4.0).abs() < 5.0 * error);
}
