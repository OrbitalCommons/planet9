use p9_2024_neptune_discovery::*;
fn main() {
    for dt in [2.0, 1.0] {
        println!(
            "165 yr backward, dt={dt} d: {:?}; paper: only a few mas",
            pluto_perturbation(165.0, dt)
        );
    }
}
