//! Prints the reproduced Table 2 statistics next to the published ones.
//!
//! Usage: `cargo run --release -p p9-2026-earth-class [n_particles]`
//! (default `N_FULL` = 1000 particles per model; about 2 min per Planet X2
//! model on 20 cores).

use p9_2026_earth_class::published::ROWS;
use p9_2026_earth_class::{reproduce_row, N_FULL};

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
    let n: usize = std::env::args()
        .nth(1)
        .and_then(|s| s.parse().ok())
        .unwrap_or(N_FULL);
    println!("Lykawka, Bernardinelli & Horner (2026), arXiv:2611.39197, Table 2");
    println!("Secular scattered-disk model, {n} particles per model, 4.5 Gyr");
    println!("(published / ours; fractions in per cent; a > 50 au, q > 25 au)\n");
    println!(
        "{:<11} {:>5} {:>15} {:>13} {:>13} {:>13} {:>15}",
        "model", "N", "r_sca/det", "F_hi", "F_ext", "F_Si30", "A_i25 (au)"
    );
    for row in ROWS {
        let s = reproduce_row(&row, n);
        println!(
            "{:<11} {:>5} {:>6.2} / {:>6.2} {} / {} {} / {} {} / {} {:>6} / {:>6.0}",
            row.label,
            s.n,
            row.r_sca_det,
            s.r_sca_det,
            pct(row.f_hi),
            pct(s.f_hi),
            pct(row.f_ext),
            pct(s.f_ext),
            opt_pct(row.f_s_i30),
            pct(s.f_s_i30),
            row.a_i25.map_or("-".to_string(), |a| format!("{a:.0}")),
            s.a_i25,
        );
    }
}
