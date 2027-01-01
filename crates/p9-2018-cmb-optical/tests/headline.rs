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

#[test]
fn neptune_future_reach_is_thousands_of_au() {
    // Abstract gives "a few thousand AU", not a precise fitted radius.
    let rows = detection_horizons();
    assert!((2000.0..5000.0).contains(&rows[2].1[0]));
}
#[test]
fn earth_future_reach_is_several_hundred_au() {
    // Abstract's "several hundred AU" comparison for CMB-S4.
    let rows = detection_horizons();
    assert!((300.0..900.0).contains(&rows[2].1[1]));
}
#[test]
fn every_horizon_reaches_the_actual_survey_flux_limit() {
    use p9_core::analysis::photometry::NEPTUNE_RADIUS_EARTH;
    use p9_core::analysis::thermal::{thermal_flux_jy, R_EARTH_M};
    for (_, limit) in SURVEYS {
        let r = thermal_horizon_au(NEPTUNE_RADIUS_EARTH, 50.0, limit);
        assert!(
            (thermal_flux_jy(50.0, NEPTUNE_RADIUS_EARTH * R_EARTH_M, r, 150e9) * 1000.0 / limit
                - 1.0)
                .abs()
                < 1e-12
        );
    }
}
#[test]
fn figure_four_difference_remains_explicit() {
    // Source-vector graph readings Neptune 1200,1700,3500 AU; Earth 270,375,770.
    // Computed horizons are systematically lower (ratios ~0.7-0.82), larger
    // than a 15% graphical reading allowance. Assert model outcome, not fit.
    for ((_, r), (n, e)) in detection_horizons().into_iter().zip(GRAPH_HORIZONS_AU) {
        assert!(r[0] / n > 0.7 && r[0] / n < 0.85);
        assert!(r[1] / e > 0.65 && r[1] / e < 0.85);
    }
}

#[test]
fn plotted_normalization_is_not_an_rj_correction() {
    use p9_core::analysis::photometry::NEPTUNE_RADIUS_EARTH;
    use p9_core::analysis::thermal::{planck_bnu, rayleigh_jeans_bnu, thermal_flux_jy, R_EARTH_M};
    let flux = thermal_flux_jy(50.0, NEPTUNE_RADIUS_EARTH * R_EARTH_M, 700.0, 150e9) * 1000.0;
    let plotted_ratio = GRAPH_NEPTUNE_FLUX_700_MJY / flux;
    let rj_ratio = rayleigh_jeans_bnu(50.0, 150e9) / planck_bnu(50.0, 150e9);
    // Broad guards on the traced discrepancy, not a fit of model inputs.
    assert!((1.7..1.9).contains(&plotted_ratio));
    assert!(rj_ratio < 1.1);
    assert!(plotted_ratio / rj_ratio > 1.6);
}
