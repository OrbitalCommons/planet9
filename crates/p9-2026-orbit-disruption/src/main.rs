//! Prints the reproduced numbers of Zeebe (2026), arXiv:2612.02363, next to
//! the published ones.
//!
//! `cargo run --release -p p9-2026-orbit-disruption [-- <runs per set> <b_max AU> [type-masses]]`
//! (default 120 runs with b < 2,500 AU; the paper-scale run is 120 10000;
//! `type-masses` gives every star its type's mass instead of spreading it).

use p9_2026_orbit_disruption::ensemble::{run_ensemble, EnsembleConfig};
use p9_2026_orbit_disruption::hd7977::{hd7977_shifts_rotated, largest_shift};
use p9_2026_orbit_disruption::population::StellarPopulation;
use p9_2026_orbit_disruption::reference::*;
use p9_2026_orbit_disruption::table1::scan_row;
use std::time::Instant;

fn main() {
    let mut args = std::env::args().skip(1);
    let n: usize = args.next().and_then(|s| s.parse().ok()).unwrap_or(120);
    let b_max: f64 = args.next().and_then(|s| s.parse().ok()).unwrap_or(2_500.0);
    let type_masses = args.next().as_deref() == Some("type-masses");
    let rule = |pop: StellarPopulation| {
        if type_masses {
            pop.with_type_masses()
        } else {
            pop
        }
    };
    let (g01, h87, r02) = (
        rule(StellarPopulation::g01()),
        rule(StellarPopulation::h87()),
        rule(StellarPopulation::r02()),
    );

    for pop in [&g01, &h87, &r02] {
        println!(
            "{}: {} types, n = {:.4} pc^-3, Eq. (5) rate {:.2} Myr^-1, injected {:.1} Myr^-1 within 1 pc",
            pop.label,
            pop.types.len(),
            pop.number_density(),
            pop.standard_rate_1pc_per_myr(),
            pop.gamma_1pc_per_myr
        );
    }

    println!("\nTable 2 ({n} runs per set, b < {b_max:.0} AU; paper 120 runs, 119 kept)");
    let sets = [
        ("G01-500", EnsembleConfig::set_500(n, b_max), g01.clone()),
        ("G01-700", EnsembleConfig::set_700(n, b_max), g01),
        ("H87-700", EnsembleConfig::set_700(n, b_max), h87),
        ("R02-700", EnsembleConfig::set_700(n, b_max), r02),
    ];
    for (k, (label, cfg, pop)) in sets.iter().enumerate() {
        let t0 = Instant::now();
        // A seed per set, so that the sets do not share geometries.
        let cfg = &EnsembleConfig {
            seed: cfg.seed + 1_000_003 * k as u64,
            ..*cfg
        };
        let r = run_ensemble(cfg, pop);
        println!(
            "  {label}: n_CE {} / N {} (paper {} / {N_RUNS}; {} with heliocentric elements) | f(4.4 Gyr) {:.3} vs {:.2} | f(0.5 Gyr) {:.3} vs {:.3} | f*(0.5 Gyr) {:.3} vs {:.3}",
            r.n_ce(),
            r.n_kept(),
            N_CE[k],
            r.n_ce_heliocentric(),
            r.f_span(),
            F_SPAN[k],
            r.f_scaled_recent(),
            F_SCALED_RECENT[k],
            r.f_star_recent(),
            F_STAR_RECENT[k]
        );
        println!(
            "    stars integrated {}, discarded runs {}, b<100 AU in {} runs, ejected {} (paper 0), q<40 AU {}, widest CE b {:.0} AU, da9 [{:.0}, {:.0}] AU (paper [{DA9_MIN_AU}, {DA9_MAX_AU}]), {:.1} s",
            r.n_encounters(),
            r.n_discarded(),
            r.n_runs_with_b_below(100.0),
            r.n_ejected(),
            r.n_planet_crossing(),
            r.max_b_ce_au(),
            r.min_da_au(),
            r.max_da_au(),
            t0.elapsed().as_secs_f64()
        );
        let in_b = |lo: f64, hi: f64| {
            r.close_encounters()
                .filter(|c| c.b_au >= lo && c.b_au < hi)
                .count()
        };
        println!(
            "    CEs by b [AU]: <500 {}, 500-1000 {}, 1000-2500 {}, 2500-5000 {}, >5000 {}; with a9 before the CE above 1.5 x initial: {}",
            in_b(0.0, 500.0),
            in_b(500.0, 1000.0),
            in_b(1000.0, 2500.0),
            in_b(2500.0, 5000.0),
            in_b(5000.0, f64::INFINITY),
            r.close_encounters()
                .filter(|c| c.a_before_au > 1.5 * cfg.orbit.a_au)
                .count()
        );
        let mut ces: Vec<_> = r.close_encounters().collect();
        ces.sort_by(|x, y| y.delta_au.total_cmp(&x.delta_au));
        for c in ces.iter().take(3) {
            println!(
                "      R{:03} t -{:.3} Gyr: m {:.2} d9 {:.0} b {:.0} v {:.1} J {:.1} theta {:.1} | a {:.0} da {:+.0} de {:+.2} dI {:+.1}",
                c.run, c.t_gyr, c.mass_solar, c.d9_au, c.b_au, c.v_kms, c.impulse_ms, c.theta_deg,
                c.a_before_au, c.da_au, c.de, c.di_deg
            );
        }
    }

    println!("\nTable 1 (20,000 random geometries per row, kept where d9 is within 10%)");
    for (k, row) in TABLE1.iter().enumerate() {
        let scan = scan_row(row, 20_000, 1_000 * k as u64);
        let (lo, hi) = scan.da_range_au();
        print!(
            "  {}: {} matches, da9 in [{lo:.0}, {hi:.0}] AU, {:.3} as strong as the printed {:+.0}",
            row.run,
            scan.matches.len(),
            scan.fraction_as_strong(),
            row.da_au
        );
        match scan.closest() {
            Some(m) => println!(
                "; closest da {:+.0} de {:+.3} dI {:+.2} (paper {:+.0} {:+.2} {:+.1})",
                m.da_au, m.de, m.di_deg, row.da_au, row.de, row.di_deg
            ),
            None => println!(),
        }
    }

    println!("\nHD 7977 (Appendix C), Gaia DR3 geometry, largest shift over 12 mean anomalies");
    for az in [0.0, 90.0, 180.0, 270.0] {
        let s = largest_shift(&hd7977_shifts_rotated(az));
        println!(
            "  impact vector turned {az:>3.0} deg: da {:.2} AU (paper: a few) | de {:.4} (paper <~ {HD7977_DE}) | dI {:.3} deg (paper <~ {HD7977_DI_DEG})",
            s.da_au, s.de, s.di_deg
        );
    }
}
