//! Prints ours against published for Emel'yanenko (2022), arXiv:2205.12297.

use p9_2022_selfgrav_disk::kuiper::{critical_lambda, finite_n_tail};
use p9_2022_selfgrav_disk::published::{
    KUIPER_THRESHOLDS, LAMBDA_OMEGA_OBS, LAMBDA_VARPI_OBS, MASSIVE_PLANETESIMAL_RANGE_EARTH,
    MD_FIDUCIAL_EARTH, N_OBSERVED, Q_AFTER_AU, Q_BEFORE_AU,
};
use p9_2022_selfgrav_disk::resonance::{mass_for_lift, scan_phases, ResonanceConfig};
use p9_2022_selfgrav_disk::setup::{massive_planetesimal_mass, massive_planetesimal_range};

const A_P: f64 = 250.0;
const Q_P: f64 = 50.0;
const N_PHASES: usize = 16;

fn main() {
    println!("Emel'yanenko (2022), arXiv:2205.12297: ours vs published\n");

    println!("Kuiper lambda thresholds (asymptotic, S3.3)");
    for (p, published) in KUIPER_THRESHOLDS {
        println!(
            "  p = {p:.2}: ours {:.3}  published {published:.2}",
            critical_lambda(p)
        );
    }
    for (name, lambda) in [("varpi", LAMBDA_VARPI_OBS), ("omega", LAMBDA_OMEGA_OBS)] {
        println!(
            "  observed lambda_{name} = {lambda:.2}: P(uniform, n = {N_OBSERVED}) = {:.4} (MC)",
            finite_n_tail(lambda, N_OBSERVED, 200_000, 2022)
        );
    }

    let (lo, hi) = massive_planetesimal_range();
    println!(
        "\nMassive planetesimal mass range (S4): ours {lo:.4}-{hi:.4} M_E  published {:.2}-{:.2} M_E",
        MASSIVE_PLANETESIMAL_RANGE_EARTH.0, MASSIVE_PLANETESIMAL_RANGE_EARTH.1
    );

    let m_p = massive_planetesimal_mass(MD_FIDUCIAL_EARTH);
    let cfg = ResonanceConfig::co_precessing(m_p, A_P, Q_P, Q_BEFORE_AU, 0.0);
    let scan = scan_phases(&cfg, N_PHASES);
    println!(
        "\nSecular resonance (App. D), m_p = {m_p:.3} M_E at (a_p, q_p) = ({A_P}, {Q_P}) au, a = {:.1} au",
        cfg.a
    );
    println!(
        "  q: {Q_BEFORE_AU} -> ours {:.1} au  published {Q_AFTER_AU} au  ratio {:.2}",
        scan.q_max,
        scan.q_max / Q_AFTER_AU
    );
    println!(
        "  90% of the lift reached at {:.0} Myr (published: 'several hundred million years', S4)",
        scan.t_rise_myr
    );
    for f in [0.6, 1.5] {
        let s = scan_phases(
            &ResonanceConfig {
                a: f * cfg.a,
                ..cfg
            },
            N_PHASES,
        );
        println!(
            "  a = {:.0} au: q_max {:.1} au, dvarpi {}",
            f * cfg.a,
            s.q_max,
            if s.librates { "librates" } else { "circulates" }
        );
    }
    for m in [0.5, 1.0, 2.0, 4.0] {
        let s = scan_phases(
            &ResonanceConfig::co_precessing(m, A_P, Q_P, Q_BEFORE_AU, 0.0),
            N_PHASES,
        );
        println!("  m_p = {m:.1} M_E: q_max {:.1} au", s.q_max);
    }
    let m_needed = mass_for_lift(A_P, Q_P, Q_BEFORE_AU, Q_AFTER_AU, N_PHASES, (0.1, 20.0));
    println!("  co-precessing mass needed for q = {Q_AFTER_AU} au: {m_needed:.2} M_E");
}
