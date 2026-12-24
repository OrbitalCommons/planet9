//! Prints the reproduced numbers of arXiv:1706.06981 next to the published ones.

use p9_2017_bimodal_nodes::analysis::{
    centaurs_passing_cut, counts_after_named_exclusions, etnos_passing_cut,
    freedman_diaconis_width, planet_for_interior_resonance, AVOIDED_RANGE_AU, PAPER_EXCLUDED,
};
use p9_2017_bimodal_nodes::nodes::{elements, monte_carlo_nodes, nodal_distances, MC_INSTANCES};
use p9_2017_bimodal_nodes::tables::{Published, TABLE1, TABLE2};

fn row(label: &str, nominal: f64, mc_sigma: f64, published: Published) {
    println!(
        "  {label:8} ours {nominal:9.3} ± {mc_sigma:<9.3} published {:9.3} ± {:<9.3}",
        published.mean, published.sigma
    );
}

fn main() {
    println!("de la Fuente Marcos & de la Fuente Marcos (2017), arXiv:1706.06981");
    println!("Centre: Eq. (1) at nominal elements; σ: {MC_INSTANCES}-draw Monte Carlo (Section 3)");
    println!("(σ for the five σ_a/a > 50 % orbits is heavy-tailed and seed-dependent)\n");

    println!("Table 1 (ETNOs), heliocentric and barycentric nodal distances (au)");
    for (k, r) in TABLE1.iter().enumerate() {
        let (hp, hm) = nodal_distances(&elements(r.a, r.e, r.i_deg, r.omega_deg));
        let (bp, bm) = nodal_distances(&elements(r.a_b, r.e_b, r.i_b_deg, r.omega_b_deg));
        let (shp, shm) = monte_carlo_nodes(
            r.a,
            r.sigma_a,
            r.e,
            r.sigma_e,
            r.i_deg,
            r.omega_deg,
            r.sigma_omega_deg,
            MC_INSTANCES,
            k as u64,
        );
        let (sbp, sbm) = monte_carlo_nodes(
            r.a_b,
            r.sigma_a,
            r.e_b,
            r.sigma_e,
            r.i_b_deg,
            r.omega_b_deg,
            r.sigma_omega_deg,
            MC_INSTANCES,
            k as u64 + 1000,
        );
        println!("{}", r.name);
        row("r+", hp, shp.sigma, r.pub_r_asc);
        row("r-", hm, shm.sigma, r.pub_r_desc);
        row("rb+", bp, sbp.sigma, r.pub_rb_asc);
        row("rb-", bm, sbm.sigma, r.pub_rb_desc);
    }

    println!("\nTable 2 (extreme Centaurs), heliocentric nodal distances (au)");
    for (k, r) in TABLE2.iter().enumerate() {
        let (rp, rm) = nodal_distances(&elements(r.a, r.e, r.i_deg, r.omega_deg));
        let (sp, sm) = monte_carlo_nodes(
            r.a,
            r.sigma_a.unwrap_or(0.0),
            r.e,
            r.sigma_e.unwrap_or(0.0),
            r.i_deg,
            r.omega_deg,
            r.sigma_omega_deg.unwrap_or(0.0),
            MC_INSTANCES,
            2000 + k as u64,
        );
        println!("{}", r.name);
        row("r+", rp, sp.sigma, r.pub_r_asc);
        row("r-", rm, sm.sigma, r.pub_r_desc);
    }

    let far: Vec<&str> = TABLE1
        .iter()
        .filter(|r| nodal_distances(&elements(r.a_b, r.e_b, r.i_b_deg, r.omega_b_deg)).0 > 200.0)
        .map(|r| r.name)
        .collect();
    println!("\nSection 3: ETNOs with barycentric r+ > 200 au: {far:?}");
    println!("  published: only the most uncertain orbits (2003 SS422, 2014 FE72)");

    let (e_named, c_named) = counts_after_named_exclusions();
    println!("\nSection 5 sample: published 41 (20 ETNOs + 21 Centaurs)");
    println!(
        "  removing the Section 4 list {PAPER_EXCLUDED:?}: {} ({e_named} + {c_named})",
        e_named + c_named
    );
    let (e_cut, c_cut) = (etnos_passing_cut().len(), centaurs_passing_cut().len());
    println!(
        "  applying σ_a/a > 50 % literally: {} ({e_cut} + {c_cut}); 2013 FS28 has 98.78/196.70 = {:.3}",
        e_cut + c_cut,
        98.78 / 196.70
    );

    let (lo, hi) = AVOIDED_RANGE_AU;
    let mid = 0.5 * (lo + hi);
    println!("\nSection 5: nodes avoid ({lo}, {hi}) au; planet whose resonance sits at {mid} au");
    println!(
        "  3:2 -> {:.1} au (published: close to 300 au)",
        planet_for_interior_resonance(mid, 3, 2)
    );
    println!(
        "  2:1 -> {:.1} au (published: nearly 360 au)",
        planet_for_interior_resonance(mid, 2, 1)
    );

    println!("\nFreedman–Diaconis bin widths 2 IQR n^(-1/3) (Section 2)");
    println!(
        "  Fig. 5 (IQR 244.5 au, n 118): {:.2} au (bins centred 150, 250, 350, 550 au => 100 au)",
        freedman_diaconis_width(244.5, 118)
    );
    println!(
        "  Fig. 1 top (IQR 2.91 au, n 1716): {:.3} au; bottom (IQR 2.33 au, n 1002): {:.3} au (no published width)",
        freedman_diaconis_width(2.91, 1716),
        freedman_diaconis_width(2.33, 1002)
    );
}
