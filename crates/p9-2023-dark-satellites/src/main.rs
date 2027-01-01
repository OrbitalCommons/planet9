//! Prints the reproduced numbers next to the published ones.

use p9_2023_dark_satellites::capture::{
    capture_volume_au3, disk_volume_au3, extrapolate_count, influence_radius_au,
    slingshot_distance_au,
};
use p9_2023_dark_satellites::reference::*;
use p9_2023_dark_satellites::tides::{detection_threshold_hz, roche_limit_m, sunlit_temperature};
use p9_core::analysis::thermal::solar_equilibrium_temp;

fn row(label: &str, ours: f64, published: f64) {
    println!(
        "{label:<42} {ours:>10.3e} {published:>10.1e} {:>6.2}",
        ours / published
    );
}

fn main() {
    let (p9, sat) = (PLANET_NINE, SATELLITE);
    let b = influence_radius_au(&p9);
    let volume = capture_volume_au3(&p9, b);
    let disk = disk_volume_au3(DISK_AU.0, DISK_AU.1, DISK_AU.2);
    let captured = |q: f64| {
        extrapolate_count(LARGE_COUNT, LARGE_DIAMETER_KM, MIN_DIAMETER_KM, q) / disk * volume
    };

    println!(
        "{:<42} {:>10} {:>10} {:>6}",
        "quantity", "ours", "Chan 2023", "ratio"
    );
    row(
        "capture distance, eq. 4 (AU)",
        slingshot_distance_au(&p9, DELTA_I_DEG.to_radians()),
        SLINGSHOT_AU,
    );
    row("capture distance, eq. 5 (AU)", b, INFLUENCE_AU);
    row("capture volume (AU^3)", volume, CAPTURE_VOLUME_AU3);
    row("scattered-disk volume (AU^3)", disk, DISK_VOLUME_AU3);
    row(
        "objects D >= 140 km per AU^3",
        captured(SIZE_SLOPE) / volume,
        DENSITY_PER_AU3,
    );
    row("captured, D >= 140 km", captured(SIZE_SLOPE), CAPTURED);
    row(
        "Roche limit, rigid (m)",
        roche_limit_m(&p9, sat.density_kg_m3, 2f64.cbrt()),
        ROCHE_LIMIT_M,
    );
    row(
        "sunlit temperature (K)",
        sunlit_temperature(p9.a_au),
        SUNLIT_K,
    );
    row("tidal heating (W)", sat.heating_w(&p9), HEATING_W);
    row("tidal temperature (K)", sat.temperature(&p9), TEMPERATURE_K);
    row(
        "warming time 10-100 K (yr)",
        sat.warming_time_yr(&p9, SPECIFIC_HEAT, 10.0, 100.0),
        WARMING_YR,
    );
    row(
        "flux at 300 GHz (Jy)",
        sat.flux_jy(&p9, 300e9),
        FLUX_300GHZ_JY,
    );
    row("flux at 20 GHz (Jy)", sat.flux_jy(&p9, 20e9), FLUX_20GHZ_JY);
    row(
        "eccentricity decay (yr)",
        sat.eccentricity_decay_yr(&p9),
        DECAY_YR,
    );

    println!("\nnot in the paper:");
    println!(
        "  captured for the quoted slope range q = {SIZE_SLOPE} +/- {SIZE_SLOPE_ERR}: {:.1} to {:.0}",
        captured(SIZE_SLOPE - SIZE_SLOPE_ERR),
        captured(SIZE_SLOPE + SIZE_SLOPE_ERR)
    );
    println!(
        "  zero-albedo sunlit temperature from the solar constants: {:.1} K",
        solar_equilibrium_temp(p9.a_au, 0.0)
    );
    println!(
        "  warming time with radiative loss: {:.2e} yr",
        sat.warming_time_radiating_yr(&p9, SPECIFIC_HEAT, 10.0, 100.0)
    );
    println!(
        "  flux at 100 and 200 GHz: {:.2} and {:.2} uJy",
        sat.flux_jy(&p9, 100e9) * 1e6,
        sat.flux_jy(&p9, 200e9) * 1e6
    );
    if let Some(nu) = detection_threshold_hz(&sat, &p9, ALMA_LIMIT_JY, 100e9, 300e9) {
        println!("  reaches ALMA's 1 uJy only above {:.0} GHz", nu / 1e9);
    }
}
