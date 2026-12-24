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
    let (sky, found) = reference_selection(100_000, 2018, 24.5);
    println!("BB21 / workspace Rubin comparison: footprint {:.4}%, detected {:.4}%; ratio to paper 61% sky statistic {:.5} (different denominator/footprint)",100.0*sky,100.0*found,found/0.61);
    for (name, lo, hi) in [("perihelion", 150.0, 350.0), ("aphelion", 600.0, 1600.0)] {
        println!(
            "Figure 1 {name} rectangle, uniform mass/distance: {:.4}% bright enough",
            100.0 * rectangle_detectable_fraction(lo, hi, 24.5, 500)
        );
    }
}
