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

#[test]
fn paper_perihelion_region_is_detectable() {
    // Section 3 says the entire 5-20 Mearth, 150-350 AU rectangle is bright.
    assert_eq!(rectangle_detectable_fraction(150.0, 350.0, 24.5, 200), 1.0);
}
#[test]
fn aphelion_region_disagreement_is_reported() {
    // Section 3 says "except for a small slice". Our Earth-density/H-G
    // calculation yields 60.45% of the uniform rectangle, leaving 39.55%
    // undetectable: NOT a small missed slice. Preserve the discrepancy.
    // The 0.002 tolerance is quadrature resolution, not paper agreement.
    let f = rectangle_detectable_fraction(600.0, 1600.0, 24.5, 300);
    assert!((f - 0.6045).abs() < 0.002, "fraction={f}");
    assert!(paper_grid_magnitude(5.0, 1600.0) > 24.5);
}
#[test]
fn posterior_selection_obeys_photometric_and_footprint_gates() {
    let (sky, found) = reference_selection(10_000, 2018, 24.5);
    let (_, shallow) = reference_selection(10_000, 2018, 21.0);
    assert!(found > 0.0 && found <= sky && sky < 1.0);
    assert!(shallow < found);
    // 61% was an all-sky cadence statistic, not this posterior's probability.
    // The result is reported without falsely asserting agreement with 61%.
}
