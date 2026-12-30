//! Prints the reproduced numbers of Matheson & Malhotra (2026),
//! arXiv:2608.05457, next to the published ones.

use p9_2026_forced_planes::laplace::{
    invariable_pole, neptune_pole, pole_from_qp, resonance_a, SecularSystem,
};
use p9_2026_forced_planes::sct25::{
    sct25_fit, sct25_theta95_deg, simulate_survey, vmf_fit, vmf_theta95_monte_carlo, SurveyModel,
};
use p9_2026_forced_planes::{
    rayleigh_width_deg, LSST_PLUTINO_N, PLUTINO_GAMMA_SCT25, PLUTINO_GAMMA_VMF, PLUTINO_N,
    PLUTINO_THETA95_SCT25_DEG, PLUTINO_THETA95_VMF_DEG, PUBLISHED_GAMMA_SIGMA,
    PUBLISHED_LSST_SHRINK, PUBLISHED_NU18_A_AU, PUBLISHED_PLANES,
};
use p9_core::analysis::poles::{pole_separation_deg, pole_vector};
use rand::SeedableRng;

fn main() {
    let sys = SecularSystem::giant_planets();
    let inv = invariable_pole();
    let nep = neptune_pole();
    println!("Laplace-Lagrange giant-planet system (J2000, DE440 states)");
    for (k, f) in sys.frequencies.iter().enumerate() {
        println!(
            "  f_{k} = {:+.4} arcsec/yr",
            f.to_degrees() * 3600.0 * 365.25
        );
    }
    let mode = sys.neptune_mode();
    let nu18 = sys.secular_resonance_a(mode, 35.0, 45.0);
    println!(
        "nu18 location: ours {:.2} au, published {PUBLISHED_NU18_A_AU} au",
        nu18.unwrap_or(f64::NAN)
    );
    println!("\nSeparations (deg) of published mean planes: ours / published");
    println!("  group      a_res  Invariable     Neptune      Laplace");
    for pl in PUBLISHED_PLANES {
        let m = pole_vector(pl.i_deg.to_radians(), pl.node_deg.to_radians());
        let a = resonance_a(&sys, pl.resonance.0, pl.resonance.1);
        let (q, p) = sys.laplace_qp(a);
        let lap = pole_from_qp(q, p);
        println!(
            "  {:8} {:6.2}  {:5.2}/{:5.2}  {:5.2}/{:5.2}  {:5.2}/{:5.2}",
            pl.label,
            a,
            pole_separation_deg(m, inv),
            pl.sep_invariable,
            pole_separation_deg(m, nep),
            pl.sep_neptune,
            pole_separation_deg(m, lap),
            pl.sep_laplace
        );
    }

    let mut rng = rand::rngs::StdRng::seed_from_u64(2608_05457);
    let vmf = vmf_theta95_monte_carlo(PLUTINO_N, PLUTINO_GAMMA_VMF, 2000, &mut rng);
    println!("\nvMF theta95 (N={PLUTINO_N}, gamma={PLUTINO_GAMMA_VMF}): ours {vmf:.2} deg, published {PLUTINO_THETA95_VMF_DEG}");

    let model = SurveyModel {
        true_pole: pole_vector(1.88_f64.to_radians(), 46.83_f64.to_radians()),
        gamma: PLUTINO_GAMMA_SCT25,
        a_range: (39.0, 39.8),
        e_range: (0.05, 0.3),
        max_latitude: 10_f64.to_radians(),
    };
    let mut theta_small = Vec::new();
    for _ in 0..4 {
        let obs = simulate_survey(&model, PLUTINO_N, &mut rng);
        let fit = sct25_fit(&obs);
        let biased = vmf_fit(&obs);
        let th = sct25_theta95_deg(&fit, &obs);
        println!(
            "  survey N={PLUTINO_N}: sct25 err {:.2} deg gamma {:.1} theta95 {:.2}; vMF err {:.2} deg gamma {:.1}",
            pole_separation_deg(fit.pole(), model.true_pole),
            fit.gamma,
            th,
            pole_separation_deg(biased.pole(), model.true_pole),
            biased.gamma
        );
        theta_small.push(th);
    }
    let th_small = theta_small.iter().sum::<f64>() / theta_small.len() as f64;
    println!("SCT25 theta95 (N={PLUTINO_N}): ours {th_small:.2} deg, published {PLUTINO_THETA95_SCT25_DEG}");
    let obs = simulate_survey(&model, LSST_PLUTINO_N, &mut rng);
    let fit = sct25_fit(&obs);
    let th_big = sct25_theta95_deg(&fit, &obs);
    println!(
        "LSST N={LSST_PLUTINO_N}: theta95 {th_big:.3} deg, shrink ours {:.2}, published {PUBLISHED_LSST_SHRINK}",
        th_small / th_big
    );
    println!("\nsigma_est = arcsin(gamma^-1/2) (bookkeeping): ours / published");
    for (g, s) in PUBLISHED_GAMMA_SIGMA {
        println!("  gamma {g:5.1}: {:.2} / {s}", rayleigh_width_deg(g));
    }
}
