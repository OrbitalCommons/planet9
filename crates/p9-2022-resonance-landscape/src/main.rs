//! Prints, for each object of Table 1, the resonances its clones hold.
//!
//! Optional arguments: clones per object, resonant cycles, sigma range.

use p9_2022_resonance_landscape::integrate::{neptune_longitude_deg, planets_at, survey};
use p9_2022_resonance_landscape::sample::TABLE_1;
use std::collections::BTreeMap;

fn main() {
    let args: Vec<f64> = std::env::args()
        .skip(1)
        .map(|s| s.parse().expect("arguments are numbers"))
        .collect();
    let arg = |i: usize, default: f64| args.get(i).copied().unwrap_or(default);
    let (count, cycles, n_sigma) = (arg(0, 61.0), arg(1, 1000.0), arg(2, 3.0));
    println!("{count} clones over +/-{n_sigma} sigma, {cycles} resonant cycles\n");
    println!(
        "{:<11} {:>6} {:>6} {:>6}  {:<12} resonances held (clones)",
        "object", "a", "psi", "ours", "published"
    );
    let found = survey(&TABLE_1, n_sigma, count as usize, cycles as usize);
    for (tno, clones) in TABLE_1.iter().zip(&found) {
        let mut held = BTreeMap::new();
        for r in clones.iter().filter_map(|c| c.1) {
            *held.entry(format!("{}:{}", r.n, r.k)).or_insert(0) += 1;
        }
        let psi = tno.varpi_deg() - neptune_longitude_deg(&planets_at(tno.t_peri_jd));
        println!(
            "{:<11} {:>6.1} {:>6.1} {:>6.1}  {:<12} {held:?}",
            tno.name,
            tno.a,
            tno.psi_deg,
            psi.rem_euclid(360.0),
            format!("{:?}", tno.published)
        );
    }
}
