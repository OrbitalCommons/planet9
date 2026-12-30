use p9_2026_variable_galactic_tides::{integrate, local_density_msun_pc3};
fn main() {
    let rho = local_density_msun_pc3();
    println!("Local midplane density: paper .108; reduced model {rho:.6}, ratio {:.5} (5% comparison tolerance)", rho / 0.108);
    let baseline = integrate(1000.0, 0.05, false);
    println!("Axisymmetric control (not a paper headline): {baseline:?}");
    let out = integrate(1000.0, 0.05, true);
    println!("Spirals: {out:?}");
    for (name, ours, paper) in [
        ("G3 max/min", out.g3_max / out.g3_min, 10.0),
        ("max |G1/G3|", out.ratio_max[0], 0.5),
        ("max |G2/G3|", out.ratio_max[1], 0.25),
        ("max |G4/G3|", out.ratio_max[2], 0.1),
        ("max |G5/G3|", out.ratio_max[3], 0.1),
        ("max |G6/G3|", out.ratio_max[4], 0.1),
    ] {
        println!(
            "{name}: ours {ours:.6}; paper ~{paper}; ratio {:.6}; within 20%: {}",
            ours / paper,
            (ours / paper - 1.0).abs() <= 0.2
        );
    }
    println!(
        "Cross terms share the abstract's collective ~0.1 scale, not three exact predictions."
    );
    println!("Reduced toy background and spiral potential, NOT the full Gaia-fitted AGAMA model or comet-flux calculation.");
}
