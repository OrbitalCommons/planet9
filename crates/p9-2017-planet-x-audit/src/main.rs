use p9_2017_planet_x_audit::*;
use p9_core::constants::{GM_JUPITER, GM_SUN, YEAR_DAYS};
use std::f64::consts::TAU;
fn main() {
    let (a, e, v) = inferred_orbit();
    println!("Derived a/e/vp: paper 234.9/.996/42.1; ours {a:.6}/{e:.8}/{v:.6}");
    let s = table_elements();
    let p = TAU * (s.a.powi(3) / (GM_SUN + GM_JUPITER)).sqrt() / YEAR_DAYS;
    println!(
        "Table2 state: a={:.6}, e={:.8}, q={:.6}, period={p:.6} yr (paper 3600; ratio {:.6})",
        s.a,
        s.e,
        s.a * (1.0 - s.e),
        p / 3600.0
    );
    for dt in [0.5, 0.25] {
        let out = experiment(dt);
        println!("dt={dt}: {out:?}");
        for ((name, ours), paper) in ["Mercury", "Venus", "Earth", "Mars"]
            .into_iter()
            .zip(out.period_changes_days)
            .zip([0.11, 0.30, 31.7, -3.10])
        {
            println!(
                "{name}: ours {ours:.6} d vs listed {paper}, ratio {:.6}",
                ours / paper
            );
        }
    }
    println!("Venus table arithmetic: 225.2-224.7=0.5, not the listed 0.30 days. Geometry not tuned to force a collision.");
}
