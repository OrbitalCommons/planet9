//! Prints the reproduced numbers of Zeebe (2026), arXiv:2612.02363, next to
//! the published ones.

use p9_2026_orbit_disruption::ensemble::{run_ensemble, EnsembleConfig};
use p9_2026_orbit_disruption::hd7977::{hd7977_shifts, median, HdConfig};
use p9_2026_orbit_disruption::population::StellarPopulation;
use p9_2026_orbit_disruption::reference::*;

fn main() {
    let pop = StellarPopulation::r02_paper();
    println!(
        "R02 stars: n = {:.3} pc^-3, <m> = {:.3} Msun, sigma = {:.1} km/s, injected {:.1} Myr^-1 within 1 pc",
        pop.n_per_pc3, pop.mean_mass_solar, pop.sigma_kms, pop.gamma_1pc_per_myr
    );
    let n = 10 * N_RUNS;
    println!("\nTable 2 ({n} runs per set; paper 119)");
    for (cfg, k, label) in [
        (EnsembleConfig::set_700(n), 3, "R02-700"),
        (EnsembleConfig::set_500(n), 0, "500 (paper G01-500)"),
    ] {
        let r = run_ensemble(&cfg, &pop);
        println!(
            "  {label}: f(4.4 Gyr) {:.3} vs {:.2} | f(0.5 Gyr) {:.3} vs {:.3} | f*(0.5 Gyr) {:.3} vs {:.3}",
            r.f_span(),
            F_SPAN[k],
            r.f_scaled_recent(),
            F_SCALED_RECENT[k],
            r.f_star_recent(),
            F_STAR_RECENT[k]
        );
        println!(
            "    encounters {} (b < {:.0} AU), CEs {}, ejected {} (paper 0), da9 [{:.0}, {:.0}] AU (paper [{DA9_MIN_AU}, {DA9_MAX_AU}])",
            r.n_encounters(),
            cfg.b_max_au,
            r.n_ce(),
            r.n_ejected(),
            r.min_da_au(),
            r.max_da_au()
        );
    }
    let s = hd7977_shifts(&HdConfig {
        n_directions: 64,
        seed: 7977,
    });
    println!(
        "\nHD 7977 (Appendix C), median over 64 directions of max over 12 anomalies:\n  da {:.2} AU (paper: a few) | de {:.4} (paper <~ {HD7977_DE}) | dI {:.3} deg (paper <~ {HD7977_DI_DEG})",
        median(s.iter().map(|x| x.da_au).collect()),
        median(s.iter().map(|x| x.de).collect()),
        median(s.iter().map(|x| x.di_deg).collect()),
    );
}
