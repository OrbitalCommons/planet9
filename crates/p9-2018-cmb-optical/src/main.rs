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
}
