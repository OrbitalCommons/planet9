use p9_2022_solar_barycentre::*;
#[test]
fn eight_planet_spectrum_is_bidecadal() {
    // Section 3/Fig3 ~19.5/19.8 years; 0.5 yr for finite-window spectral resolution.
    let p = peak_period(&series(false), 8.0, 35.0);
    assert!((p - 19.8).abs() < 0.5, "p={p}");
}
#[test]
fn ninth_planet_changes_dominant_peak() {
    let p = peak_period(&series(true), 8.0, 35.0);
    assert!((p - 11.9).abs() < 0.3, "p={p}");
}
#[test]
fn secondary_eight_year_peak() {
    let p = peak_period(&series(true), 8.0, 9.0);
    assert!((p - 8.4).abs() < 0.2, "p={p}");
}
#[test]
fn saturn_component() {
    let p = peak_period(&series(true), 28.0, 31.0);
    assert!((p - 29.6).abs() < 0.6, "p={p}");
}
