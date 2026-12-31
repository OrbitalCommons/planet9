//! Print ours vs published for Nesvorný et al. (2023), arXiv:2308.11059.

use p9_2023_radial_distribution::census::{detached_sdos, select};
use p9_2023_radial_distribution::cluster::{
    n_stars_for_chi_ratio, plummer_central_density_pc3, plummer_radius_for_chi_ratio,
    CLUSTER_MASS_MSUN, PLUMMER_RADIUS_PC,
};
use p9_2023_radial_distribution::des::{des_a_in_box, des_detached_a, ks_test, weighted_a};
use p9_2023_radial_distribution::encounter::{
    chi_for_even_odds, p_close_encounter, CLOSE_ENCOUNTER_AU, CLUSTER2_STAR_D_AU,
    NOMINAL_CHI_MYR_PC3,
};
use p9_2023_radial_distribution::experiment::{
    close_star, cluster1_history, cold_classical_excitation, encounter_window, geometry_ensemble,
    stored_checkpoint, window_ensemble, FULL_RUN_N_DISK, FULL_RUN_STAR_SEED, NOMINAL_GEOMETRY,
};
use p9_2023_radial_distribution::nbody::Settings;
use p9_2023_radial_distribution::populations::{
    count_d10, mass_mearth, rayleigh_mean, CC_SIGMA_I_DEG, CLUSTER2_OUTER,
    CLUSTER_WHOLE_FERNANDEZ_PCT, GALAXY_OUTER, GALAXY_WHOLE_OORT_PCT,
};
use p9_2023_radial_distribution::stars::{kroupa_mean_mass, mc_close_encounter_probability};
use rand::rngs::StdRng;
use rand::SeedableRng;

fn row(name: &str, ours: f64, published: &str) {
    println!("{name:<48} {ours:>12.4e}   published {published}");
}

fn main() {
    println!("Nesvorny et al. (2023), arXiv:2308.11059\n");

    let p = p_close_encounter(CLOSE_ENCOUNTER_AU, NOMINAL_CHI_MYR_PC3);
    row("P(d < 200 au), chi = 1e4 Myr pc^-3", p, "0.25 (Sect. 5)");
    let chi50 = chi_for_even_odds(CLOSE_ENCOUNTER_AU);
    row("chi for P = 50%, Myr pc^-3", chi50, "2.5e4 (Sect. 5)");
    let ratio = chi50 / NOMINAL_CHI_MYR_PC3;
    row(
        "N stars for P = 50% (T = 10 Myr)",
        n_stars_for_chi_ratio(ratio),
        "2500 (Sect. 5)",
    );
    row(
        "r_P for P = 50%, eta ~ r_P^-3, pc",
        plummer_radius_for_chi_ratio(ratio),
        "0.14 (Sect. 5)",
    );
    row(
        "Plummer central density, pc^-3",
        plummer_central_density_pc3(CLUSTER_MASS_MSUN, PLUMMER_RADIUS_PC),
        "1.7e4 (Sect. 2)",
    );
    row(
        "CC mean inclination, deg",
        rayleigh_mean(CC_SIGMA_I_DEG),
        "2.1 (Sect. 4)",
    );
    row(
        "Galaxy Oort fraction, 4-30 au, %",
        GALAXY_WHOLE_OORT_PCT.iter().sum(),
        "~3 (Sect. 3)",
    );
    row(
        "Cluster Fernandez fraction, 4-30 au, % (C1)",
        CLUSTER_WHOLE_FERNANDEZ_PCT[0],
        "~7 (Sect. 3)",
    );
    row(
        "Cluster Fernandez fraction, 4-30 au, % (C2)",
        CLUSTER_WHOLE_FERNANDEZ_PCT[1],
        "~7 (Sect. 3)",
    );
    row(
        "Fernandez cloud mass (Cluster2), M_earth",
        mass_mearth(CLUSTER2_OUTER.fernandez_cloud_pct),
        "1.3 (Sect. 3)",
    );
    row(
        "Oort cloud mass (Cluster2), M_earth",
        mass_mearth(CLUSTER2_OUTER.oort_pct()),
        "1 (Sect. 3)",
    );
    row(
        "Fernandez cloud D>10 km (Cluster2)",
        count_d10(CLUSTER2_OUTER.fernandez_cloud_pct),
        "5e8 (Sect. 3)",
    );
    row(
        "Oort cloud D>10 km (Cluster2)",
        count_d10(CLUSTER2_OUTER.oort_pct()),
        "4e8 (Sect. 3)",
    );
    row(
        "Inner SDOs D>10 km, low end (Galaxy)",
        count_d10(GALAXY_OUTER.scattered_disk_pct),
        "2.4e7 (Sect. 3)",
    );
    row(
        "Inner SDOs D>10 km, high end (Cluster2)",
        count_d10(CLUSTER2_OUTER.scattered_disk_pct),
        "4e7 (Sect. 3)",
    );

    let mut rng = StdRng::seed_from_u64(2023);
    row(
        "P(d < 200 au), Monte Carlo of the Sect. 2 recipe",
        mc_close_encounter_probability(&mut rng, CLOSE_ENCOUNTER_AU, NOMINAL_CHI_MYR_PC3, 40_000),
        "0.25 (Sect. 5)",
    );
    row(
        "Kroupa IMF mean mass, M_sun",
        kroupa_mean_mass(),
        "0.38 (Sect. 2)",
    );
    row(
        "DES detached SDOs, 60 < a < 200 au",
        des_detached_a(200.0).len() as f64,
        "92 (Fig. 8)",
    );
    row(
        "DES detached SDOs, 60 < a < 500 au",
        des_detached_a(500.0).len() as f64,
        "99 (Fig. 9)",
    );
    row(
        "DES scattering SDOs, 25 < q < 35 au",
        des_a_in_box(60.0, 500.0, 25.0, 35.0).len() as f64,
        "31 (Fig. 10)",
    );

    println!("\nEncounter window from the stored Cluster1 checkpoint (t = 5.15 Myr):");
    let checkpoint = stored_checkpoint();
    let history = cluster1_history(FULL_RUN_STAR_SEED);
    let settings = Settings::default();
    let control = encounter_window(&checkpoint, &history, None, &settings);
    row(
        "Detached SDOs made without the close star",
        detached_sdos(&control, 500.0).len() as f64,
        "none (Fig. 7)",
    );
    let geometries = geometry_ensemble(4, 7);
    let runs = &window_ensemble(
        &checkpoint,
        &history,
        &[CLUSTER2_STAR_D_AU],
        &geometries,
        &settings,
    )[0]
    .1;
    let implanted: usize = runs
        .iter()
        .map(|s| select(s, (50.0, 250.0), (35.0, f64::INFINITY)).len())
        .sum();
    row(
        "Implanted at 50-250 au, q > 35 au, % of disk",
        100.0 * implanted as f64 / (runs.len() * FULL_RUN_N_DISK) as f64,
        "0.15-0.17 (Table 1, Cluster2 excess)",
    );
    for (a_max, published) in [(200.0, "0.84 (Fig. 8)"), (500.0, "0.82 (Fig. 9)")] {
        let pooled: Vec<_> = runs.iter().flat_map(|s| detached_sdos(s, a_max)).collect();
        let ks = ks_test(&des_detached_a(a_max), &weighted_a(&pooled, true));
        row(
            &format!("K-S p vs DES, 60 < a < {a_max} au (biased)"),
            ks.p,
            published,
        );
    }
    let cc = cold_classical_excitation(
        &checkpoint,
        &history,
        close_star(CLUSTER2_STAR_D_AU, &NOMINAL_GEOMETRY),
        200,
        11,
        &settings,
    );
    row(
        "Cold Classical inclination excitation, deg",
        cc.delta_i_deg,
        "~1 (Sect. 4)",
    );
    println!(
        "\nThe three 10 Myr models and the distance scan are the ignored tests of tests/paper_scale.rs."
    );
}
