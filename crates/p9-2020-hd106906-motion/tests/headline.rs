use p9_2020_hd106906_motion::*;
#[test]
fn projected_velocity_matches_paper_uncertainty() {
    // Section 6.2 OFTI 1.2+/-0.2 km/s; straight-line fit must lie in quoted 1 sigma.
    assert!((fit_motion().speed_kms - 1.2).abs() < 0.2);
}
#[test]
fn escape_velocity_from_mass_and_separation() {
    // Paper 2.6 km/s rounded to 0.1 km/s: half-unit allowance.
    assert!((fit_motion().escape_kms - 2.6).abs() < 0.05);
}
#[test]
fn speed_ratio_matches_paper_uncertainty() {
    let f = fit_motion();
    assert!((f.speed_kms / f.escape_kms - 0.48).abs() < 0.08);
}
#[test]
fn formal_uncertainty_is_comparable() {
    // Simplified fit ignores cross-coordinate/cross-epoch calibration covariance;
    // require same scale as published 0.2 km/s, not identical posterior errors.
    assert!((fit_motion().sigma_speed_kms - 0.2).abs() < 0.1);
}
