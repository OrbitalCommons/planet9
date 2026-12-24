use p9_2022_solar_barycentre::*;
fn main() {
    for p9 in [false, true] {
        let s = series(p9);
        println!(
            "P9={p9}: dominant period {:.3} yr (paper ~19.8 / ~11.9)",
            peak_period(&s, 8.0, 35.0)
        );
    }
    let s = series(true);
    println!(
        "Secondary periods: paper 8.4/29.6; ours {:.3}/{:.3}",
        peak_period(&s, 8.0, 9.0),
        peak_period(&s, 28.0, 31.0)
    );
    println!("No sunspot correlation or causal influence is inferred.");
}
