use p9_2022_mirror_planet::*;
fn main() {
    println!(
        "Rx at 1000 K: Eq12 ~5e6 m; ours {:.3} (ratio {:.5})",
        density_scale_m(1000.0),
        density_scale_m(1000.0) / 5e6
    );
    println!(
        "Fig1 magnitude range ~26.5-29; computed grid {:?}",
        magnitude_range()
    );
    for t in [10.0, 50.0] {
        println!(
            "5 Mearth, ordinary fraction 0.01%, T={t}: {:?}",
            envelope(5.0, 0.0001, t)
        );
    }
}
