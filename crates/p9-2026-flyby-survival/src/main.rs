//! Print the reproduced numbers of Dahlen, Edelman & Martin (2026)
//! (arXiv:2611.41595) next to the published ones.
//!
//! `cargo run --release -p p9-2026-flyby-survival [n_runs [sigma dof m_min m_max]]`;
//! the default is the paper's 1,050,040 flybys of the stated population,
//! `Population::STATED` (Rayleigh σ = 21 km/s, Salpeter 0.1–10 M☉), which
//! is the headline result. The optional population arguments run the same
//! ensemble for another chi speed law (σ, degrees of freedom) and Salpeter
//! range, e.g. the inferred (not stated) `21 2 0.1 1`
//! (`Population::CAPPED_1MSUN`) or `40.37 2 0.1 10`
//! (`Population::TABLE1_SPEED`).

use std::time::Instant;

use p9_2026_flyby_survival::analytic::{
    cross_section_rate_per_yr, expected_flybys_within, implied_speed_kms, p_at_least_one,
};
use p9_2026_flyby_survival::sampling::Population;
use p9_2026_flyby_survival::simulation::{run_ensemble, Outcome};
use p9_2026_flyby_survival::{AGE_YR, ANALYTIC_A_AU, B_MAX_AU, PAPER_N_RUNS};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let arg = |k: usize| args.get(k).and_then(|s| s.parse::<f64>().ok());
    let n = arg(1).map(|x| x as usize).unwrap_or(PAPER_N_RUNS);
    let stated = Population::STATED;
    let pop = Population {
        sigma_kms: arg(2).unwrap_or(stated.sigma_kms),
        speed_dof: arg(3).map(|x| x as u32).unwrap_or(stated.speed_dof),
        m_min: arg(4).unwrap_or(stated.m_min),
        m_max: arg(5).unwrap_or(stated.m_max),
    };
    let label = if pop == stated {
        "the paper's stated population (headline result)"
    } else if pop == Population::CAPPED_1MSUN {
        "INFERRED, not stated: Salpeter cut at 1 M☉"
    } else {
        "an alternative population, not stated by the paper"
    };
    println!("Running {label}");
    println!(
        "Population: σ = {} km/s, ν = {} (⟨v⟩ = {:.2} km/s, 1/⟨1/v⟩ = {:.2} km/s), Salpeter {}–{} M☉ (⟨M⟩ = {:.3}, ⟨M²⟩ = {:.3})",
        pop.sigma_kms,
        pop.speed_dof,
        pop.speed_moment(1),
        1.0 / pop.speed_moment(-1),
        pop.m_min,
        pop.m_max,
        pop.mass_moment(1.0),
        pop.mass_moment(2.0)
    );

    println!(
        "Table 1: flybys within d over 4.5 Gyr (ours vs published); the paper's column implies v = {:.2} km/s",
        implied_speed_kms(1000.0, 1.69)
    );
    for (d, p_pub, n_pub) in [
        (50.0, 0.0042, 0.00423),
        (500.0, 0.345, 0.423),
        (1000.0, 0.816, 1.69),
        (5000.0, 0.999, 42.3),
    ] {
        let n_ours = expected_flybys_within(d, &pop);
        println!(
            "  d = {d:>5} AU: N = {n_ours:.4} (paper {n_pub}, ratio {:.3}), P = {:.2}% (paper {:.2}%)",
            n_ours / n_pub,
            100.0 * p_at_least_one(n_ours),
            100.0 * p_pub
        );
    }

    let gamma = cross_section_rate_per_yr(ANALYTIC_A_AU, &pop);
    println!(
        "Eq. 10: Γ = {gamma:.3e} /yr (paper 6.12e-13, ratio {:.2}), P = {:.3}% (paper 0.275%)",
        gamma / 6.12e-13,
        100.0 * p_at_least_one(gamma * AGE_YR)
    );

    let t0 = Instant::now();
    let s = run_ensemble(n, 20_261_130, &pop);
    println!(
        "\nSimulation: {} flybys within {B_MAX_AU} AU in {:.1} s",
        s.n_runs,
        t0.elapsed().as_secs_f64()
    );
    println!(
        "  ejections {} (paper 2756 of 1050040), clean {} (1848), messy {} (908); clean but Pluto–Neptune resonance broken {} (paper 0)",
        s.n_ejected(),
        s.n_clean,
        s.n_messy,
        s.n_clean_resonance_broken
    );
    println!(
        "  counts: P9 {} Solar {} Hybrid {} cross-no-impact {} messy-in-cross {} messy-sunward {} messy-beyond-200 {} clean-both {} Sun-only-messy {} label-changed {}",
        s.n_p9,
        s.n_solar,
        s.n_hybrid,
        s.n_cross_no_impact,
        s.n_messy_in_cross,
        s.n_messy_closer_to_sun,
        s.n_messy_beyond_200,
        s.n_clean_sunward_and_beyond_200,
        s.n_messy_sun_only,
        s.n_label_changed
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
        "  non-messy flybys through the cross section {:.3}% of all (paper 0.469%), {:.1}% of them clean ejections (paper 22.3%); messy in cross section {}",
        100.0 * s.clean_cross_fraction(),
        100.0 * s.cross_section_success(),
        s.n_messy_in_cross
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
    println!(
        "  planets: Sun-only tracers would call {} ejections messy; {} labels change with mutual gravity",
        s.n_messy_sun_only, s.n_label_changed
    );
    println!("  Fig. 5 (median / 95th pct / max of: Sun distance, P9 distance AU, M☉, v km/s):");
    for (name, class) in [
        ("messy", Outcome::Messy),
        ("P9", Outcome::P9Ejection),
        ("Solar", Outcome::SolarEjection),
        ("Hybrid", Outcome::HybridEjection),
    ] {
        let fmt = |q: f64| {
            s.class_quantiles(class, q)
                .map(|x| format!("{:5.0} {:5.0} {:5.2} {:5.1}", x[0], x[1], x[2], x[3]))
                .unwrap_or_default()
        };
        println!("    {name:>6}: {} | {} | {}", fmt(0.5), fmt(0.95), fmt(1.0));
    }
    println!("  Fig. 3 (closest approach to P9 AU: any %, clean %):");
    for (d, any, clean) in s.fig3_curve(1).iter().take(10) {
        println!("    {d:>6.1}: {any:6.2} {clean:6.2}");
    }
    for (d, any, clean) in s.fig3_curve(20) {
        println!("    {d:>6.1}: {any:6.3} {clean:6.3}  (100 AU bins)");
    }

    let n1000 = expected_flybys_within(B_MAX_AU, &pop);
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
