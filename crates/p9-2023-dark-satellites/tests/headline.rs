//! Headline reproduction of Chan (2023), arXiv:2301.13471.
//!
//! Unless a test says otherwise, tolerances are the rounding of the published
//! value: 5% for two significant figures, and 10-20% for the one-figure values
//! the paper gives with "about" or "~".

use approx::assert_relative_eq;
use p9_2023_dark_satellites::capture::{
    capture_volume_au3, disk_volume_au3, extrapolate_count, influence_radius_au,
    slingshot_distance_au,
};
use p9_2023_dark_satellites::reference::*;
use p9_2023_dark_satellites::tides::{
    detection_threshold_hz, roche_limit_m, sunlit_temperature, Satellite,
};
use p9_core::analysis::thermal::solar_equilibrium_temp;

fn disk() -> f64 {
    disk_volume_au3(DISK_AU.0, DISK_AU.1, DISK_AU.2)
}

fn captured(q: f64) -> f64 {
    let volume = capture_volume_au3(&PLANET_NINE, influence_radius_au(&PLANET_NINE));
    extrapolate_count(LARGE_COUNT, LARGE_DIAMETER_KM, MIN_DIAMETER_KM, q) / disk() * volume
}

#[test]
fn capture_distances() {
    let slingshot = slingshot_distance_au(&PLANET_NINE, DELTA_I_DEG.to_radians());
    assert_relative_eq!(slingshot, SLINGSHOT_AU, max_relative = 0.01);
    let influence = influence_radius_au(&PLANET_NINE);
    assert_relative_eq!(influence, INFLUENCE_AU, max_relative = 0.01);
}

#[test]
fn capture_and_disk_volumes() {
    let volume = capture_volume_au3(&PLANET_NINE, influence_radius_au(&PLANET_NINE));
    assert_relative_eq!(volume, CAPTURE_VOLUME_AU3, max_relative = 0.02);
    assert_relative_eq!(disk(), DISK_VOLUME_AU3, max_relative = 0.01);
}

#[test]
fn about_twenty_objects_captured() {
    let count = extrapolate_count(LARGE_COUNT, LARGE_DIAMETER_KM, MIN_DIAMETER_KM, SIZE_SLOPE);
    assert_relative_eq!(count / disk(), DENSITY_PER_AU3, max_relative = 0.01);
    assert_relative_eq!(captured(SIZE_SLOPE), CAPTURED, max_relative = 0.1);
}

#[test]
fn captured_count_spans_a_factor_of_45_over_the_slope_error() {
    // Not in the paper, which quotes q = 8.2 +/- 1.5 but propagates only 8.2.
    let low = captured(SIZE_SLOPE - SIZE_SLOPE_ERR);
    let high = captured(SIZE_SLOPE + SIZE_SLOPE_ERR);
    assert_relative_eq!(low, 3.1, max_relative = 0.02);
    assert_relative_eq!(high, 141.0, max_relative = 0.02);
}

#[test]
fn roche_limit() {
    // The paper gives "~2e4 km" and no formula. The rigid-body coefficient
    // yields 2.4e4 km, which rounds to it; the fluid one yields 4.7e4 km.
    let rho = SATELLITE.density_kg_m3;
    let rigid = roche_limit_m(&PLANET_NINE, rho, 2f64.cbrt());
    assert_relative_eq!(rigid, 2.42e7, max_relative = 0.01);
    assert_eq!((rigid / 1e7).round() * 1e7, ROCHE_LIMIT_M);
    assert!(roche_limit_m(&PLANET_NINE, rho, 2.44) > 2.0 * ROCHE_LIMIT_M);
}

#[test]
fn sunlight_alone_gives_13_k() {
    let t = sunlit_temperature(PLANET_NINE.a_au);
    assert_relative_eq!(t, SUNLIT_K, max_relative = 0.04);
    // Eq. (7) is the ordinary zero-albedo, fast-rotator balance.
    assert_relative_eq!(
        t,
        solar_equilibrium_temp(PLANET_NINE.a_au, 0.0),
        max_relative = 0.01
    );
}

#[test]
fn tidal_heating_and_temperature() {
    assert_relative_eq!(
        SATELLITE.heating_w(&PLANET_NINE),
        HEATING_W,
        max_relative = 0.02
    );
    assert_relative_eq!(
        SATELLITE.temperature(&PLANET_NINE),
        TEMPERATURE_K,
        max_relative = 0.01
    );
}

#[test]
fn figure_3_temperatures() {
    // Legend of Fig. 3: 70, 119 and 199 K for radii of 50, 100 and 200 km.
    for (radius_m, published) in FIGURE_3_TEMPERATURES {
        let satellite = Satellite {
            radius_m,
            ..SATELLITE
        };
        let t = satellite.temperature(&PLANET_NINE);
        assert_relative_eq!(t, published, max_relative = 0.01);
    }
}

#[test]
fn warming_time() {
    // "~1e4 yr". Without losses the heat needed gives 0.86e4 yr; letting the
    // satellite radiate as it warms gives 1.00e4 yr. The paper does not say
    // which it computed, and both round to the published value.
    let free = SATELLITE.warming_time_yr(&PLANET_NINE, SPECIFIC_HEAT, 10.0, 100.0);
    let radiating = SATELLITE.warming_time_radiating_yr(&PLANET_NINE, SPECIFIC_HEAT, 10.0, 100.0);
    assert_relative_eq!(free, WARMING_YR, max_relative = 0.2);
    assert_relative_eq!(radiating, WARMING_YR, max_relative = 0.02);
    let hot = SATELLITE.warming_time_radiating_yr(&PLANET_NINE, SPECIFIC_HEAT, 10.0, 120.0);
    assert!(hot.is_infinite());
}

#[test]
fn radio_flux() {
    assert_relative_eq!(
        SATELLITE.flux_jy(&PLANET_NINE, 300e9),
        FLUX_300GHZ_JY,
        max_relative = 0.1
    );
    assert_relative_eq!(
        SATELLITE.flux_jy(&PLANET_NINE, 20e9),
        FLUX_20GHZ_JY,
        max_relative = 0.05
    );
}

#[test]
fn alma_limit_is_reached_only_above_200_ghz() {
    // Sec. 4 gives "~1 uJy at 100-300 GHz", ALMA's quoted limit. The fiducial
    // satellite is four times fainter than that at 100 GHz.
    let at_100 = SATELLITE.flux_jy(&PLANET_NINE, 100e9);
    assert_relative_eq!(at_100, 0.25 * ALMA_LIMIT_JY, max_relative = 0.02);
    let nu = detection_threshold_hz(&SATELLITE, &PLANET_NINE, ALMA_LIMIT_JY, 100e9, 300e9)
        .expect("reaches the limit by 300 GHz");
    assert_relative_eq!(nu, 203e9, max_relative = 0.01);
}

#[test]
fn eccentricity_decay_time() {
    assert_relative_eq!(
        SATELLITE.eccentricity_decay_yr(&PLANET_NINE),
        DECAY_YR,
        max_relative = 0.1
    );
}

#[test]
fn figure_3_curves_break_the_radius_scaling_of_eq_10() {
    // Does not reproduce. Eq. (10) with the legend's temperatures gives 6.4
    // times the plotted flux for 50 km and 4.1 times for 200 km; only the
    // 100 km curve agrees. The 200 km curve is what R = 100 km gives at 199 K,
    // as if R^2 had not been updated. The 50 km offset is unexplained. 8%
    // covers reading the curves off a logarithmic axis.
    for ((radius_m, plotted), ratio) in FIGURE_3_FLUXES_100GHZ.into_iter().zip([6.4, 1.0, 4.1]) {
        let satellite = Satellite {
            radius_m,
            ..SATELLITE
        };
        let ours = satellite.flux_jy(&PLANET_NINE, 100e9);
        assert_relative_eq!(ours / plotted, ratio, max_relative = 0.08);
    }
}
