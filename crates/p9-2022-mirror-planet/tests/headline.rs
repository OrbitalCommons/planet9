use p9_2022_mirror_planet::*;
#[test]
fn hydrostatic_scale_matches_rounded_equation() {
    // Eq.12 coefficient 5e8 cm at 1000 K, density 1 g/cm3; one-digit rounding.
    assert!((density_scale_m(1000.0) / 5e6 - 1.0).abs() < 0.1);
}
#[test]
fn full_envelope_grid_matches_figure_one_brightness_range() {
    // Graph spans approximately 26.5-29 mag; allow 0.3 mag for graph reading,
    // rounded Rx, and the explicitly adopted solar absolute magnitude.
    let (bright, faint) = magnitude_range();
    assert!((bright - 26.5).abs() < 0.3, "bright={bright}");
    assert!((faint - 29.0).abs() < 0.5, "faint={faint}");
}
#[test]
fn temperature_and_ordinary_mass_change_optical_surface() {
    let a = envelope(5.0, 0.0001, 10.0);
    let b = envelope(5.0, 0.1, 50.0);
    assert!(b.optical_radius_m > a.optical_radius_m && b.magnitude < a.magnitude);
    assert!(b.optical_radius_m < b.mirror_radius_m);
}
