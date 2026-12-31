//! Prints the reproduced numbers next to the published ones.
//! `cargo run --release -p p9-2017-binary-stripping` (about 3.5 min: eight
//! realizations of the Monte Carlo for each of three selections).

use p9_2017_binary_stripping::chance::{
    isotropic_pair_probability, mean_and_scatter, monte_carlo, pair_count, pair_count_p_value,
    Epoch, PairFractions, PERIHELION_CUT_DEG, POLE_CUT_DEG, SEED,
};
use p9_2017_binary_stripping::hill::{
    perturber_hill_radius_au, primary_hill_radius_au, PERTURBER_MASS_RANGE_EARTH,
};
use p9_2017_binary_stripping::pair::{
    pair_geometry, RF98_BARYCENTRIC, RF98_HELIOCENTRIC, VN112_BARYCENTRIC, VN112_HELIOCENTRIC,
};
use p9_2017_binary_stripping::published as p;
use p9_core::constants::AU_KM;

/// Independent realizations (seeds `SEED`, `SEED + 1`, ...) behind each
/// quoted Monte Carlo mean and scatter.
const N_REALIZATIONS: u64 = 8;

fn row(label: &str, ours: f64, published: f64) {
    println!(
        "  {label:<40} ours {ours:>11.5}   published {published:>9}   ratio {:.3}",
        ours / published
    );
}

fn main() {
    println!("Table 1 pair, 474640 - 2013 RF98 (Sect. 2.1)");
    println!("  relative differences (heliocentric, as published)");
    let g = pair_geometry(&VN112_HELIOCENTRIC, &RF98_HELIOCENTRIC);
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
    for (column, g, vn112, rf98, aphelia) in [
        (
            "heliocentric",
            g,
            VN112_HELIOCENTRIC,
            RF98_HELIOCENTRIC,
            (p::APHELION_VN112_AU, p::APHELION_RF98_AU),
        ),
        (
            "barycentric",
            pair_geometry(&VN112_BARYCENTRIC, &RF98_BARYCENTRIC),
            VN112_BARYCENTRIC,
            RF98_BARYCENTRIC,
            p::APHELION_BARYCENTRIC_AU,
        ),
    ] {
        println!("  {column} columns (the published pole separation is barycentric)");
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
        row("aphelion 474640 (AU)", vn112.aphelion(), aphelia.0);
        row("aphelion 2013 RF98 (AU)", rf98.aphelion(), aphelia.1);
    }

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
        (Epoch::Perigee, "cuts at perigee (as specified, adopted)"),
        (Epoch::Random, "cuts at a random epoch (variant)"),
        (Epoch::Perihelion, "cuts at perihelion (variant)"),
    ] {
        let runs: Vec<_> = (0..N_REALIZATIONS)
            .map(|k| monte_carlo(200_000, 10_000_000, epoch, SEED + k))
            .collect();
        let pop = &runs[0].0;
        println!(
            "\n  Monte Carlo, {label}: {N_REALIZATIONS} realizations of 200 000 survivors, 10^7 pairs"
        );
        println!(
            "  first realization: {} orbits drawn, {:.1}% pass the 90 AU cut, {:.1}% of those pass q and dec, {:.1}% of all survive (paper: about 20%)",
            pop.drawn,
            100.0 * pop.within_distance as f64 / pop.drawn as f64,
            100.0 * pop.q_dec_pass_fraction(),
            100.0 * pop.survivor_fraction()
        );
        let column = |pick: fn(&PairFractions) -> f64| {
            mean_and_scatter(&runs.iter().map(|(_, f)| pick(f)).collect::<Vec<_>>())
        };
        for (name, (mean, sd), published) in [
            (
                "P(alpha_q < 15 deg)",
                column(|f| f.perihelion),
                p::MC_PERIHELION_FRACTION,
            ),
            (
                "P(alpha_p < 5 deg)",
                column(|f| f.pole),
                p::MC_POLE_FRACTION,
            ),
            (
                "joint P (published is an upper bound)",
                column(|f| f.joint),
                p::MC_JOINT_UPPER,
            ),
            (
                "independent product (upper bound)",
                column(|f| f.perihelion * f.pole),
                p::MC_PRODUCT_UPPER,
            ),
        ] {
            println!(
                "  {name:<40} ours {mean:.6} +- {sd:.6} (scatter of one realization)   published {published}   ratio {:.3}",
                mean / published
            );
        }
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
