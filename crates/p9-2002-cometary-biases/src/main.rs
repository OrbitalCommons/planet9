//! Prints the paper's numbers next to the reproduced ones.

use nalgebra::Vector3;
use p9_2002_cometary_biases::bands::{chance, narrowest_zone, BandCase, CASES};
use p9_2002_cometary_biases::catalogue::{murray_1a, MURRAY, MURRAY_ORIGINAL};
use p9_2002_cometary_biases::clones::{parent_population, run, visible, Setup, Start};
use p9_2002_cometary_biases::isotropy::{chance_of_amplitude, TABLE_2};

fn main() {
    println!("Table 2, chance of the first-harmonic amplitude");
    for row in TABLE_2 {
        println!(
            "  {:<17} published {:.3}  ours {:.4}",
            row.sample,
            row.chance,
            chance_of_amplitude(row.amplitude, row.n)
        );
    }

    println!("Sec. 4, chance that a band at any orientation holds k of n comets");
    for BandCase {
        label,
        band,
        k,
        n,
        published,
    } in CASES
    {
        let e = chance(band, k, n, 20_000, 1);
        println!(
            "  {label:<26} {k}/{n}  published {published:.1e}  ours {:.2e} +- {:.0e}  ratio {:.2}",
            e.p,
            e.err,
            e.p / published
        );
    }

    let original: Vec<Vector3<f64>> = MURRAY[..MURRAY_ORIGINAL]
        .iter()
        .map(|c| c.ecliptic())
        .collect();
    println!(
        "Table 3, narrowest band holding Murray's 12 listed comets: {:.1} deg; all 14 class 1A: {:.1} deg",
        narrowest_zone(&original).to_degrees(),
        narrowest_zone(&murray_1a()).to_degrees()
    );

    println!("Sec. 4.2, clones brought below 5 au in 30 Myr (published: 19 in plane, 0 out)");
    for start in [Start::Perihelion, Start::Random(1), Start::Random(2)] {
        let clones = run(Setup {
            steps_per_orbit: 400.0,
            start,
            stride: 1,
        });
        let n = visible(&clones, true);
        println!(
            "  {start:?}: {n} in plane, {} out; parent population {:.1e} (published 3e9)",
            visible(&clones, false),
            parent_population(10.0, n as f64 / 20_000.0)
        );
    }
}
