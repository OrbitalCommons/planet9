use p9_2018_cmb_optical::*;
use p9_core::{analysis::photometry::absolute_magnitude, coords::parallax::annual_parallax_arcsec};
#[test]
fn half_year_parallax() {
    // Eq. 3 is a one-significant-figure scaling; 3% covers its rounded 10 arcmin.
    assert!((annual_parallax_arcsec(700.0) / 60.0 / 10.0 - 1.0).abs() < 0.03);
}
#[test]
fn beam_crossing_distance() {
    // Section 3 rounds the same scaling to 4700 AU; allow 3%.
    assert!((beam_distance_au(1.5) / 4700.0 - 1.0).abs() < 0.03);
}
#[test]
fn asteroid_mm_flux() {
    // Approximate ~0.1 mJy, one significant figure: half a last-place unit.
    assert!((asteroid_flux_mjy() - 0.1).abs() < 0.05);
}
#[test]
fn asteroid_absolute_magnitude() {
    // Section 4.3 H~15: half a magnitude covers the integer rounding.
    assert!((absolute_magnitude(2.0, 0.15) - 15.0).abs() < 0.5);
}
