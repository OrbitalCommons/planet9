//! Compare the independently computed flux with the source-vector normalization.
use p9_2018_cmb_optical::{detection_horizons, GRAPH_HORIZONS_AU, GRAPH_NEPTUNE_FLUX_700_MJY};
use p9_core::analysis::photometry::NEPTUNE_RADIUS_EARTH;
use p9_core::analysis::thermal::{planck_bnu, rayleigh_jeans_bnu, thermal_flux_jy, R_EARTH_M};
fn main() {
    let model = thermal_flux_jy(50.0, NEPTUNE_RADIUS_EARTH * R_EARTH_M, 700.0, 150e9) * 1000.0;
    let rj = rayleigh_jeans_bnu(50.0, 150e9) / planck_bnu(50.0, 150e9);
    println!("Planck F700 = {model:.9} mJy; Fig3 ~{GRAPH_NEPTUNE_FLUX_700_MJY}; ratio {:.9}; RJ/Planck {rj:.9}", GRAPH_NEPTUNE_FLUX_700_MJY / model);
    for ((survey, distances), graph) in detection_horizons().iter().zip(GRAPH_HORIZONS_AU) {
        println!(
            "{survey}: Neptune {:.6} vs graph ~{} AU; Earth {:.6} vs ~{} AU",
            distances[0], graph.0, distances[1], graph.1
        );
    }
}
