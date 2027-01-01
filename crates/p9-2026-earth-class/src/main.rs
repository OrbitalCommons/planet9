//! Prints the reproduced Table 2 statistics next to the published ones,
//! from the direct N-body model (Neptune and Planet X2 massive, Jupiter-
//! Uranus averaged; see `nbody`).
//!
//! Usage: `cargo run --release -p p9-2026-earth-class [n_particles] [t_myr]`
//! (default `N_PAPER` = 56 particles per model for 4500 Myr: ~11
//! CPU-hours, 2.2 h at 6 threads; set RAYON_NUM_THREADS to cap the
//! threads).

use p9_2026_earth_class::model::DistantStats;
use p9_2026_earth_class::nbody::{run_models, Giants};
use p9_2026_earth_class::published::ROWS;
use p9_2026_earth_class::{table2_configs, N_PAPER};

fn pct(x: f64) -> String {
    if x.is_nan() {
        "  -  ".to_string()
    } else {
        format!("{:5.1}", 100.0 * x)
    }
}

fn opt_pct(x: Option<f64>) -> String {
    x.map_or("  -  ".to_string(), pct)
}

fn main() {
    let mut args = std::env::args().skip(1);
    let n: usize = args.next().and_then(|s| s.parse().ok()).unwrap_or(N_PAPER);
    let t_myr: f64 = args.next().and_then(|s| s.parse().ok()).unwrap_or(4500.0);
    println!("Lykawka, Bernardinelli & Horner (2026), arXiv:2611.39197, Table 2");
    println!("Direct N-body (Neptune + Planet X2 massive), {n} particles per model, {t_myr} Myr");
    println!("(published / ours ± 1σ; fractions in per cent; a > 50 au, q > 25 au)\n");
    println!(
        "{:<11} {:>4} {:>4} {:>4} {:>4} {:>18} {:>17} {:>17} {:>17} {:>20}",
        "model",
        "N",
        "res",
        "sca",
        "det",
        "r_sca/det",
        "F_hi",
        "F_ext",
        "F_Si30 (n)",
        "A_i25 au (95% CI)"
    );
    let results = run_models(&table2_configs(n, t_myr * 1e6, Giants::NeptuneDirect));
    for (row, res) in ROWS.iter().zip(&results) {
        let s = res.stats();
        let sig = |p: f64| pct(DistantStats::binomial_sigma(p, s.n));
        println!(
            "{:<11} {:>4} {:>4} {:>4} {:>4} {:>5.2} / {:>5.2} ×{:<4.2} {} / {} ±{} {} / {} ±{} {} / {} ({:>2}) {:>5} / {:>4.0} ({:.0}-{:.0})",
            row.label,
            s.n,
            s.n_resonant,
            s.n_scattered,
            s.n_detached,
            row.r_sca_det,
            s.r_sca_det,
            s.ln_r_sigma().exp(),
            pct(row.f_hi),
            pct(s.f_hi),
            sig(row.f_hi),
            pct(row.f_ext),
            pct(s.f_ext),
            sig(row.f_ext),
            opt_pct(row.f_s_i30),
            pct(s.f_s_i30),
            s.n_sednoids,
            row.a_i25.map_or("-".to_string(), |a| format!("{a:.0}")),
            s.a_i25,
            s.a_i25_ci.0,
            s.a_i25_ci.1,
        );
    }
    // Unresolved Bulirsch-Stoer encounters are numerical retirements, kept
    // apart from physical removals and out of the statistics above.
    println!("\nmodel       survived removed unresolved");
    for (row, res) in ROWS.iter().zip(&results) {
        println!(
            "{:<11} {:>8} {:>7} {:>10}",
            row.label,
            res.survivors().len(),
            res.n_removed(),
            res.n_unresolved()
        );
    }
}
