//! Print the reproduced numbers of Dahlen, Edelman & Martin (2026)
//! (arXiv:2611.41595) next to the published ones.
//!
//! `cargo run --release -p p9-2026-flyby-survival [n_runs]`; the default is
//! the paper's 1,050,040 flybys.

use std::time::Instant;

use p9_2026_flyby_survival::analytic::{
    cross_section_rate_per_yr, expected_flybys_within, p_at_least_one,
};
use p9_2026_flyby_survival::simulation::run_ensemble;
use p9_2026_flyby_survival::{AGE_YR, ANALYTIC_A_AU, B_MAX_AU, PAPER_N_RUNS};

fn main() {
    let n: usize = std::env::args()
        .nth(1)
        .and_then(|s| s.parse().ok())
        .unwrap_or(PAPER_N_RUNS);

    println!("Table 1: flybys within d over 4.5 Gyr (ours vs published)");
    for (d, p_pub, n_pub) in [
        (50.0, 0.0042, 0.00423),
        (500.0, 0.345, 0.423),
        (1000.0, 0.816, 1.69),
        (5000.0, 0.999, 42.3),
    ] {
        let n_ours = expected_flybys_within(d);
        println!(
            "  d = {d:>5} AU: N = {n_ours:.4} (paper {n_pub}, ratio {:.3}), P = {:.2}% (paper {:.2}%)",
            n_ours / n_pub,
            100.0 * p_at_least_one(n_ours),
            100.0 * p_pub
        );
    }

    let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU);
    println!(
        "Eq. 10: Γ = {gamma:.3e} /yr (paper 6.12e-13, ratio {:.2}), P = {:.3}% (paper 0.275%)",
        gamma / 6.12e-13,
        100.0 * p_at_least_one(gamma * AGE_YR)
    );

    let t0 = Instant::now();
    let s = run_ensemble(n, 20_261_130);
    println!(
        "\nSimulation: {} flybys within {B_MAX_AU} AU in {:.1} s",
        s.n_runs,
        t0.elapsed().as_secs_f64()
    );
    println!(
        "  ejections {} (paper 2756 of 1050040), clean {}, messy {}",
        s.n_ejected(),
        s.n_clean,
        s.n_messy
    );
    println!(
        "  ejection rate {:.3}% (paper 0.262%), clean rate {:.3}% (paper 0.176%)",
        100.0 * s.ejection_rate(),
        100.0 * s.clean_rate()
    );
    println!(
        "  messy share {:.1}% (paper 32.9%)",
        100.0 * s.messy_fraction()
    );
    let (p9, solar, hybrid) = s.subtype_fractions();
    println!(
        "  clean subtypes: P9 {:.1}% (paper 59.4), Solar {:.1}% (32.3), Hybrid {:.1}% (8.4)",
        100.0 * p9,
        100.0 * solar,
        100.0 * hybrid
    );
    println!(
        "  cross-section flybys ending in clean ejection {:.1}% (paper 22.3%)",
        100.0 * s.cross_section_success()
    );
    if s.n_messy > 0 {
        println!(
            "  messy: closer to Sun than P9 {:.1}% (paper 98.5), beyond 200 AU of P9 {:.1}% (91.5)",
            100.0 * s.n_messy_closer_to_sun as f64 / s.n_messy as f64,
            100.0 * s.n_messy_beyond_200 as f64 / s.n_messy as f64
        );
    }
    if s.n_clean > 0 {
        println!(
            "  clean with both: {:.1}% (paper 31.9)",
            100.0 * s.n_clean_sunward_and_beyond_200 as f64 / s.n_clean as f64
        );
    }

    let n1000 = expected_flybys_within(B_MAX_AU);
    println!("\nEq. 4: P(ejection over 4.5 Gyr) = N(<1 kAU) × rate");
    println!(
        "  clean: ours {:.3}% (our N {:.2}); with paper's N = 1.69: {:.3}%  (paper 0.297%)",
        100.0 * n1000 * s.clean_rate(),
        n1000,
        100.0 * 1.69 * s.clean_rate()
    );
    println!(
        "  any:   ours {:.3}%; with paper's N = 1.69: {:.3}%  (paper 0.444%)",
        100.0 * n1000 * s.ejection_rate(),
        100.0 * 1.69 * s.ejection_rate()
    );
}
