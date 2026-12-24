use p9_2018_lsst_detectability::*;
fn main() {
    println!(
        "Coverage: paper 61%; ours {:.3}% (published input fractions)",
        100.0 * searchable_sky_fraction(0.63, 0.969)
    );
    println!(
        "Nightly reach: paper ~75 AU; reflex {:.3} AU; circular {:.3} AU (ratio {:.4})",
        reflex_reach_au(1.0, 0.5),
        circular_reach_au(1.0, 0.5),
        circular_reach_au(1.0, 0.5) / 75.0
    );
}
