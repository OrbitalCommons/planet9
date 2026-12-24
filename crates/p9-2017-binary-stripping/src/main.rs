//! Prints the reproduced numbers next to the published ones.
//! `cargo run --release -p p9-2017-binary-stripping` (about 20 s).

use p9_2017_binary_stripping::chance::{
    isotropic_pair_probability, pair_count, pair_count_p_value, pair_fractions,
    synthetic_population, Epoch, PERIHELION_CUT_DEG, POLE_CUT_DEG,
};
use p9_2017_binary_stripping::hill::{
    perturber_hill_radius_au, primary_hill_radius_au, PERTURBER_MASS_RANGE_EARTH,
};
use p9_2017_binary_stripping::pair::{pair_geometry, RF98, VN112};
use p9_2017_binary_stripping::published as p;
use p9_core::constants::AU_KM;
use rand::rngs::StdRng;
use rand::SeedableRng;

fn row(label: &str, ours: f64, published: f64) {
    println!(
        "  {label:<40} ours {ours:>11.5}   published {published:>9}   ratio {:.3}",
        ours / published
    );
}

fn main() {
    println!("Table 1 pair, 474640 - 2013 RF98 (Sect. 2.1)");
    let g = pair_geometry(&VN112, &RF98);
    row("delta a (AU)", g.delta_a, p::DELTA_A_AU);
    row("delta e", g.delta_e, p::DELTA_E);
    row("delta i (deg)", g.delta_i_deg, p::DELTA_I_DEG);
    row("delta node (deg)", g.delta_node_deg, p::DELTA_NODE_DEG);
    row(
        "delta arg. perihelion (deg)",
        g.delta_peri_deg,
        p::DELTA_PERI_DEG,
    );
    row(
        "delta tau_q (days)",
        g.delta_tau_q_days,
        p::DELTA_TAU_Q_DAYS,
    );
    row("pole separation (deg)", g.pole_sep_deg, p::POLE_SEP_DEG);
    row(
        "perihelion separation (deg)",
        g.perihelion_sep_deg,
        p::PERIHELION_SEP_DEG,
    );
    row(
        "perihelion-velocity separation (deg)",
        g.velocity_sep_deg,
        p::VELOCITY_SEP_DEG,
    );
    row(
        "aphelion 474640 (AU)",
        VN112.aphelion(),
        p::APHELION_VN112_AU,
    );
    row(
        "aphelion 2013 RF98 (AU)",
        RF98.aphelion(),
        p::APHELION_RF98_AU,
    );

    println!("\nChance alignment (Sects. 2.2, 2.4)");
    row(
        "pairs among 28 ETNOs",
        pair_count(p::N_ETNOS) as f64,
        p::PAIR_COUNT as f64,
    );
    row(
        "p-value, 2 qualifying pairs",
        pair_count_p_value(p::N_QUALIFYING_PAIRS, p::N_ETNOS),
        p::PAIR_P_VALUE,
    );
    let iso = isotropic_pair_probability(POLE_CUT_DEG, PERIHELION_CUT_DEG);
    row(
        "isotropic per-pair probability",
        iso,
        p::ISOTROPIC_PROBABILITY,
    );
    row(
        "isotropic expected pairs (N = 28)",
        iso * pair_count(p::N_ETNOS) as f64,
        p::ISOTROPIC_EXPECTED_PAIRS,
    );

    for (epoch, label) in [
        (Epoch::Random, "cuts at a random epoch (adopted)"),
        (Epoch::Perihelion, "cuts at perihelion (variant)"),
    ] {
        let mut rng = StdRng::seed_from_u64(1709_06813);
        let pop = synthetic_population(200_000, epoch, &mut rng);
        let f = pair_fractions(&pop.survivors, 10_000_000, &mut rng);
        println!(
            "\n  Monte Carlo, {label}: {} orbits drawn, {} survive",
            pop.drawn,
            pop.survivors.len()
        );
        println!(
            "  q and dec cuts keep {:.1}% of orbits within 90 AU (paper: about 20%)",
            100.0 * pop.q_dec_pass_fraction()
        );
        row(
            "P(alpha_q < 15 deg)",
            f.perihelion,
            p::MC_PERIHELION_FRACTION,
        );
        row("P(alpha_p < 5 deg)", f.pole, p::MC_POLE_FRACTION);
        row(
            "joint P (published is an upper bound)",
            f.joint,
            p::MC_JOINT_UPPER,
        );
        row(
            "independent product (upper bound)",
            f.perihelion * f.pole,
            p::MC_PRODUCT_UPPER,
        );
    }

    println!("\nHill radii (Sect. 4)");
    let (m_lo, m_hi) = PERTURBER_MASS_RANGE_EARTH;
    row(
        "perturber, 2 Earth masses (AU)",
        perturber_hill_radius_au(m_lo),
        p::PERTURBER_HILL_AU.0,
    );
    row(
        "perturber, 20 Earth masses (AU)",
        perturber_hill_radius_au(m_hi),
        p::PERTURBER_HILL_AU.1,
    );
    let rh = primary_hill_radius_au();
    row("binary primary (AU)", rh, p::PRIMARY_HILL_AU);
    println!(
        "  binary primary = {:.3e} km (published: of order 1e6 km)",
        rh * AU_KM
    );
}
