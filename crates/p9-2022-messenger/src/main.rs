use p9_2022_messenger::*;
fn main() {
    for (d, t) in [(300.0, 32.0), (600.0, 65.0)] {
        let ours = flight_time_years(d, 60.0, 100_000);
        println!(
            "{d} AU: N-body paper {t} yr; radial model {ours:.5} yr, ratio {:.5}",
            ours / t
        );
    }
    println!(
        "Isotropic 7-degree band: paper 12%; ours {:.4}% (not hypothesis odds)",
        100.0 * isotropic_band_probability(7.0)
    );
    println!("Radiant and Planet Nine association NOT reproduced.");
}
