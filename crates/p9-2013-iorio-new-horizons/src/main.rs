//! Prints the reproduction of arXiv:1301.3831 next to the published numbers.

use p9_2013_iorio_new_horizons::published::*;
use p9_2013_iorio_new_horizons::{distance_for_signal, range_signal, Perturber, SunModel};
use p9_core::constants::{EARTH_MASS_SOLAR, MASS_JUPITER_SOLAR};

const MODELS: [(SunModel, &str); 2] = [
    (SunModel::Pinned, "Sun pinned"),
    (SunModel::FreeFalling, "Sun free-falling"),
];

fn main() {
    let rock = ROCK_ICE_MASS_EARTH * EARTH_MASS_SOLAR;
    let tyche = TYCHE_MASS_JUPITER * MASS_JUPITER_SOLAR;
    let p2p = |px: &Perturber, sun| range_signal(px, sun, SPAN_YEARS).peak_to_peak_m();

    println!("Iorio (2013), arXiv:1301.3831: New Horizons range signal of a distant PX");
    println!("6 yr from 2015-Jan-01; signal = Earth-New Horizons range with PX minus without\n");

    println!(
        "Fig. A: 0.7 M_earth at 4,500 au, e 0.07, I 35, node 60, peri 50 deg; signal at 6 yr (m)"
    );
    println!("  f_X    published   Sun pinned   Sun free-falling");
    for (f, end_pub) in FIG_A_END_M {
        let px = Perturber::fig_a(rock, ROCK_ICE_DISTANCE_AU, f);
        println!(
            "  {f:>4.0}   {end_pub:>8.1}   {:>10.2}   {:>10.3}",
            range_signal(&px, SunModel::Pinned, SPAN_YEARS).last_m(),
            range_signal(&px, SunModel::FreeFalling, SPAN_YEARS).last_m()
        );
    }

    let fig_f = Perturber::fig_a(tyche, TYCHE_DISTANCE_AU, 0.0);
    println!("\nFig. F, f_X = 0: 5 M_J at 60,000 au; signal at 6 yr (m)");
    println!(
        "  published {FIG_F_END_F0_M:.0} (text: 'of the order of 10 m or so'); Sun pinned {:.1}; Sun free-falling {:.3}",
        range_signal(&fig_f, SunModel::Pinned, SPAN_YEARS).last_m(),
        range_signal(&fig_f, SunModel::FreeFalling, SPAN_YEARS).last_m()
    );

    println!("\nPeak-to-peak signal over 6 yr, Fig. A geometry with f_X = 0 (m):");
    let cases = [
        (
            "0.7 M_earth at 100 au",
            rock,
            100.0,
            "1,500-7,000 over 100-175 au",
        ),
        (
            "0.7 M_earth at 175 au",
            rock,
            175.0,
            "1,500-7,000 over 100-175 au",
        ),
        ("1 M_J at 10,000 au", MASS_JUPITER_SOLAR, 10_000.0, "1,000"),
        ("5 M_J at 20,000 au", tyche, 20_000.0, "about 1,200"),
        ("1 M_sun at 3e6 au", 1.0, SUN_LIKE_DISTANCE_AU, "about 10"),
    ];
    for (label, mass, a_au, pub_text) in cases {
        let px = Perturber::fig_a(mass, a_au, 0.0);
        println!(
            "  {label:<22} published {pub_text:<28} Sun pinned {:>9.1}   Sun free-falling {:>10.4}",
            p2p(&px, SunModel::Pinned),
            p2p(&px, SunModel::FreeFalling)
        );
    }

    println!("\nDistance at which the peak-to-peak signal is 10 m (au), Fig. A geometry, f_X = 0:");
    for (label, mass, d_pub) in [
        ("0.7 M_earth", rock, ROCK_ICE_DISTANCE_AU),
        ("5 M_J", tyche, TYCHE_DISTANCE_AU),
        ("1 M_sun", 1.0, SUN_LIKE_DISTANCE_AU),
    ] {
        print!("  {label:<12} published {d_pub:>9.0}");
        for (sun, name) in MODELS {
            let d = distance_for_signal(
                &Perturber::fig_a(mass, 1.0e3, 0.0),
                sun,
                SPAN_YEARS,
                RANGE_ACCURACY_M,
                (200.0, 1.0e8),
            );
            print!("   {name} {d:>9.0} (x{:.2})", d / d_pub);
        }
        println!();
    }
}
