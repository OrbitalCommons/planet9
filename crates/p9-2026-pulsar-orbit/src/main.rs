use p9_2026_pulsar_orbit::*;
use p9_core::constants::DAY_S;
fn main() {
    let (a, j) = circular_amplitudes(15.0, 100.0);
    for (name, ours, paper) in [
        ("a/c [Hz]", a, 8.9e-20),
        ("j/c [Hz2]", j, 1.8e-29),
        ("Pdot (1 d)", a * DAY_S, 7.7e-15),
        ("fddot (200 Hz)", j * 200.0, 3.5e-27),
    ] {
        println!(
            "{name}: paper {paper:e}; ours {ours:e}; ratio {:.6}",
            ours / paper
        );
    }
    println!("Synthetic orbit inversion/degeneracy: cargo test. Original timing mass fits NOT reproduced.");
}
