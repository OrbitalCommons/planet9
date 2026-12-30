//! Prints ours vs published for Siraj, Chyba & Tremaine (2026),
//! arXiv:2612.08196. Pass `--nbody` to add the reduced-scale belt run
//! (about a minute on 20 cores), or `--nbody-full` for the paper's
//! 2 × 800 particles over 100 Myr.

use p9_2026_cold_classical::geometry::{ejection_ceiling, focusing_factor, match_time};
use p9_2026_cold_classical::nbody::{run_belt, BeltConfig, Planet};
use p9_2026_cold_classical::published::*;
use p9_2026_cold_classical::secular::{
    forced_inclination, particle_nodal_rates, ring_nodal_rate, s8, A_CC_AU,
};
use p9_2026_cold_classical::stirring::{
    hot_stirring_irms_deg, self_stirring_irms_deg, single_bin_irms_deg, size_bins,
    surface_density_cgs, total_mass_earth, ALBEDO_COLD,
};

fn num(x: f64) -> String {
    if x != 0.0 && x.abs() < 1e-2 {
        format!("{x:.3e}")
    } else {
        format!("{x:.4}")
    }
}

fn row(name: &str, ours: f64, published: f64) {
    println!(
        "{name:<44} {:>11} {:>11} {:>7.2}",
        num(ours),
        num(published),
        ours / published
    );
}

fn main() {
    println!(
        "{:<44} {:>11} {:>11} {:>7}",
        "quantity", "ours", "published", "ratio"
    );
    println!("-- Sec. 5.2, Laplace-Lagrange (model) --");
    let (b, b_n) = particle_nodal_rates(A_CC_AU);
    row("B at 44.5 AU (″/yr)", b, B_ARCSEC_YR);
    row("B_n (″/yr)", b_n, B_N_ARCSEC_YR);
    row("s8 (″/yr)", s8(), S8_ARCSEC_YR);
    row(
        "i_forced, i_N = 1.8° (deg)",
        forced_inclination(I_NEPTUNE_DEG, b_n, s8(), b),
        I_FORCED_DEG,
    );
    let s_belt = ring_nodal_rate(A_CC_AU, 20.0, 30.0, 15.0, -1.0, 400);
    row(
        "disk rate at belt, 15 M⊕ Σ∝1/a (″/yr)",
        s_belt,
        S_DISK_BELT_ARCSEC_YR,
    );
    row(
        "i_forced with disk (bookkeeping, deg)",
        forced_inclination(
            I_NEPTUNE_DEG,
            b_n,
            s8() + S_DISK_NEPTUNE_ARCSEC_YR,
            b + s_belt,
        ),
        I_FORCED_DISK_DEG,
    );

    println!("-- Secs. 2-3, size distribution and OSI02 stirring (model) --");
    let bins = size_bins(5.0, 300.0, 14, ALBEDO_COLD, 1.0);
    let m = total_mass_earth(&bins);
    row("M_CC (M⊕)", m, M_CC_EARTH);
    row("Σ (g cm⁻²)", surface_density_cgs(m), SIGMA_CGS);
    row(
        "self-stirred i_rms, 4.5 Gyr (deg)",
        self_stirring_irms_deg(&bins),
        I_SELF_DEG,
    );
    row(
        "same, all mass in D = 300 km (deg)",
        single_bin_irms_deg(&bins),
        I_SELF_SINGLE_BIN_DEG,
    );
    row(
        "hot-population i_rms (deg)",
        hot_stirring_irms_deg(true),
        I_HOT_DEG,
    );
    row(
        "same, no dwarf planets (deg)",
        hot_stirring_irms_deg(false),
        I_HOT_NO_DWARFS_DEG,
    );

    println!("-- Secs. 6.7-6.8 (bookkeeping) --");
    row(
        "ejection ceiling at 42.5 AU",
        ejection_ceiling(50.0, 42.5),
        CEILING_INNER,
    );
    row(
        "ejection ceiling at 46.5 AU",
        ejection_ceiling(50.0, 46.5),
        CEILING_OUTER,
    );
    row(
        "t_match at a_p = 150 AU (Myr)",
        match_time(150.0, 50.0, 55.0, T_BEST_MYR),
        T_MATCH_150_MYR,
    );
    row(
        "focusing factor, a_p = 55 AU",
        focusing_factor(3.0, 55.0, 50.0, 47.0),
        FOCUSING_55,
    );

    let args: Vec<String> = std::env::args().collect();
    let cfg = if args.iter().any(|a| a == "--nbody-full") {
        Some(BeltConfig::paper_scale(Planet::best_fit()))
    } else if args.iter().any(|a| a == "--nbody") {
        Some(BeltConfig::reduced(Planet::best_fit()))
    } else {
        None
    };
    if let Some(cfg) = cfg {
        println!(
            "-- Sec. 6, best-fit planet, {} × {} particles (model) --",
            cfg.seeds.len(),
            cfg.particles_per_seed
        );
        let run = run_belt(&cfg);
        if let Some(best) = run.best() {
            row("best χ²ν", best.chi2_nu, CHI2_BEST);
            row("time of best χ²ν (Myr)", best.t_myr, T_BEST_MYR);
            row(
                "σe(46.5)/σe(42.5) at best",
                best.profile.sigma_e_rise(),
                SIGMA_E_RISE,
            );
            row(
                "bound fraction at best",
                best.bound_fraction,
                BOUND_FRACTION_MIN,
            );
        }
    } else {
        println!("(pass --nbody or --nbody-full for the Sec. 6 belt run)");
    }
}
