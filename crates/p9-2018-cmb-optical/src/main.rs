use p9_2018_cmb_optical::*;
use p9_core::{analysis::photometry::absolute_magnitude, coords::parallax::annual_parallax_arcsec};
fn main() {
    println!(
        "Half-year parallax: paper ~10 arcmin; ours {:.4}",
        annual_parallax_arcsec(700.0) / 60.0
    );
    println!(
        "1.5 arcmin beam distance: paper ~4700 AU; ours {:.3}",
        beam_distance_au(1.5)
    );
    println!(
        "Asteroid flux: paper ~0.1 mJy; ours {:.5}; H: paper ~15; ours {:.3}",
        asteroid_flux_mjy(),
        absolute_magnitude(2.0, 0.15)
    );
    // Approximate readings of Figure 4 on logarithmic axes; NOT text precision.
    let graph = [(1100.0, 260.0), (1600.0, 380.0), (3300.0, 800.0)];
    for ((name, reach), (neptune, earth)) in detection_horizons().into_iter().zip(graph) {
        println!("{name}: Neptune {:.1} AU vs Fig4 ~{neptune} (ratio {:.3}); Earth {:.1} vs Fig4 ~{earth} (ratio {:.3}); 5/10 Mearth extensions {:.1}/{:.1} AU",reach[0],reach[0]/neptune,reach[1],reach[1]/earth,reach[2],reach[3]);
    }
}
