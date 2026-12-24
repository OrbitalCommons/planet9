//! Print ours vs published for Nesvorný et al. (2023), arXiv:2308.11059.

use p9_2023_radial_distribution::cluster::{
    n_stars_for_chi_ratio, plummer_central_density_pc3, plummer_radius_for_chi_ratio,
    CLUSTER_MASS_MSUN, PLUMMER_RADIUS_PC,
};
use p9_2023_radial_distribution::encounter::{
    chi_for_even_odds, p_close_encounter, CLOSE_ENCOUNTER_AU, NOMINAL_CHI_MYR_PC3,
};
use p9_2023_radial_distribution::populations::{
    count_d10, mass_mearth, rayleigh_mean, CC_SIGMA_I_DEG, CLUSTER2_OUTER,
    CLUSTER_WHOLE_FERNANDEZ_PCT, GALAXY_OUTER, GALAXY_WHOLE_OORT_PCT,
};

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
}
