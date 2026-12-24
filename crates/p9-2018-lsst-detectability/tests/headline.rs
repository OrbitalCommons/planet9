use p9_2018_lsst_detectability::*;
#[test]
fn sky_coverage_arithmetic() {
    // Section 2.1 rounds its result to an integer percent: half a percent tolerance.
    assert!((searchable_sky_fraction(0.63, 0.969) - 0.61).abs() < 0.005);
}
#[test]
fn reflex_only_nightly_reach() {
    // Published ~75 AU, approximate reflex calculation; 2% rounding allowance.
    assert!((reflex_reach_au(1.0, 0.5) / 75.0 - 1.0).abs() < 0.02);
}
#[test]
fn circular_orbit_discrepancy_is_not_tuned_away() {
    // Full circular opposition motion gives ~65 AU, not 75 (~0.87 ratio).
    // Assert the threshold itself and the discrepancy, not agreement with 75.
    let r = circular_reach_au(1.0, 0.5);
    assert!((circular_motion_arcsec_hour(r) - 2.0).abs() < 1e-10);
    assert!((64.0..67.0).contains(&r));
    assert!(r / 75.0 < 0.9);
}
