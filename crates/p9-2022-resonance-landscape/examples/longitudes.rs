//! Prints the non-uniformity in longitude of perihelion (Sec. 4.2).
//!
//! Optional arguments: clones per object, integration span in Myr. The paper
//! uses 300 and 40.

use p9_2022_resonance_landscape::integrate::phase_distribution;
use p9_2022_resonance_landscape::longitude::{
    half_asymmetry, rebin, variation, varpi_distribution, Epoch,
};
use p9_2022_resonance_landscape::sample::{Tno, SHARED, TABLE_1};
use rayon::prelude::*;

fn main() {
    let args: Vec<f64> = std::env::args()
        .skip(1)
        .map(|s| s.parse().expect("arguments are numbers"))
        .collect();
    let clones = args.first().map_or(300, |&c| c as usize);
    let span_yr = args.get(1).copied().unwrap_or(40.0) * 1e6;
    let phases: Vec<Vec<f64>> = TABLE_1
        .par_iter()
        .map(|t| phase_distribution(t, clones, span_yr))
        .collect();
    let (shared, shared_phases): (Vec<Tno>, Vec<Vec<f64>>) = TABLE_1
        .iter()
        .copied()
        .zip(phases.iter().cloned())
        .filter(|(t, _)| SHARED.contains(&t.name))
        .unzip();

    println!("{clones} clones per object, {:.0} Myr", span_yr / 1e6);
    println!("published: variation 5% (all 23), 9% (9 shared); asymmetry 1-2%\n");
    for (label, objects, phases) in [
        ("all 23", &TABLE_1[..], &phases),
        ("9 shared", &shared[..], &shared_phases),
    ] {
        for epoch in [Epoch::AsPublished, Epoch::AtPerihelion] {
            let varpi = varpi_distribution(objects, phases, epoch);
            let by_width = [10, 20, 30].map(|w| 100.0 * variation(&rebin(&varpi, w)));
            println!(
                "{label:<9} {:<13} variation {:.1}/{:.1}/{:.1}% (10/20/30 deg bins), asymmetry {:+.1}%",
                format!("{epoch:?}"),
                by_width[0],
                by_width[1],
                by_width[2],
                100.0 * half_asymmetry(&varpi)
            );
        }
    }
}
