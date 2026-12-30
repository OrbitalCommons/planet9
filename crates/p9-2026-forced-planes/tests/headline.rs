//! Headline reproduction of Matheson & Malhotra (2026), arXiv:2608.05457.
//!
//! Values from this build (`cargo run --release -p p9-2026-forced-planes`):
//!
//! | quantity                          | published        | ours   |
//! |-----------------------------------|------------------|--------|
//! | Plutino plane − Laplace plane     | 4.76° (Table 1)  | 4.39°  |
//! | Plutino plane − invariable plane  | 1.77° (Table 1)  | 1.77°  |
//! | Plutino plane − Neptune plane     | 2.46° (Table 1)  | 2.46°  |
//! | ν18 location                      | ≈ 40.3 au (§3)   | 40.53  |
//! | vMF θ95%, N = 446, γ = 31.5       | 1.19° (Table 1)  | ≈ 1.2° |
//! | SCT25 θ95%, N = 446, γ = 26.4     | 2.04° (Table 2)  | ≈ 1.8° |
//! | LSST shrink, N = 5220 vs 446      | ≈ 3.4 (§5)       | ≈ 3.4  |
//!
//! The Laplace-plane and ν18 numbers are model outputs of our
//! Laplace-Lagrange system; the gap (Plutino−Laplace ratio 0.92, ν18 off by
//! 0.23 au) is attributed to osculating vs mean planetary elements. The θ95%
//! numbers come from fitting synthetic surveys; SCT25's width depends on the
//! survey geometry (ours: a pure |β| < 10° cut), ratio ≈ 0.88.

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
use rand::rngs::StdRng;
use rand::SeedableRng;

fn plutino_survey() -> SurveyModel {
    SurveyModel {
        true_pole: pole_vector(1.88_f64.to_radians(), 46.83_f64.to_radians()),
        gamma: PLUTINO_GAMMA_SCT25,
        a_range: (39.0, 39.8),
        e_range: (0.05, 0.3),
        max_latitude: 10_f64.to_radians(),
    }
}

/// The modal decomposition rebuilds every planet's present (q, p), and one
/// eigenfrequency is zero (the invariable-plane mode).
#[test]
fn secular_system_is_consistent() {
    let sys = SecularSystem::giant_planets();
    for (j, pl) in sys.planets.iter().enumerate() {
        let (q, p) = sys.planet_qp_from_modes(j);
        assert!(
            (q - pl.q).abs() < 1e-10 && (p - pl.p).abs() < 1e-10,
            "{}",
            pl.name
        );
    }
    let fmax = sys.frequencies[0].abs();
    assert!(sys.frequencies.iter().any(|f| f.abs() < 1e-8 * fmax));
}

/// Separations of the published Plutino plane from the invariable plane and
/// Neptune's plane (Table 1, sct25 row: 1.77°, 2.46°). Both reference
/// planes are computed from p9-core's DE440 J2000 states; the published
/// values are rounded to 0.01°, so the tolerance is 0.02°.
#[test]
fn plutino_invariable_and_neptune_separations() {
    let pl = PUBLISHED_PLANES[0];
    let m = pole_vector(pl.i_deg.to_radians(), pl.node_deg.to_radians());
    let inv = pole_separation_deg(m, invariable_pole());
    let nep = pole_separation_deg(m, neptune_pole());
    assert!((inv - pl.sep_invariable).abs() < 0.02, "invariable {inv}");
    assert!((nep - pl.sep_neptune).abs() < 0.02, "neptune {nep}");
}

/// Same check for every group of Tables 2 and 3 (the published (i, Ω) are
/// rounded to 0.01°, so 0.03° covers the rounding).
#[test]
fn all_groups_invariable_and_neptune_separations() {
    let inv = invariable_pole();
    let nep = neptune_pole();
    for pl in PUBLISHED_PLANES {
        let m = pole_vector(pl.i_deg.to_radians(), pl.node_deg.to_radians());
        let si = pole_separation_deg(m, inv);
        let sn = pole_separation_deg(m, nep);
        assert!(
            (si - pl.sep_invariable).abs() < 0.03,
            "{} inv {si}",
            pl.label
        );
        assert!((sn - pl.sep_neptune).abs() < 0.03, "{} nep {sn}", pl.label);
    }
}

/// Plutino plane − Laplace plane: published 4.76° (Table 1), ours 4.39°
/// (ratio 0.92). The Laplace plane at 39.45 au sits 1 au inside the ν18
/// singularity, where the forced inclination is steep in a and in s8, so
/// the 0.2 au shift of our ν18 (osculating vs mean elements) moves it by
/// tenths of a degree. Tolerance 0.5°; the large-separation conclusion
/// ("distinct at very high confidence", θ95% = 2.04°) is unchanged.
#[test]
fn plutino_laplace_separation() {
    let sys = SecularSystem::giant_planets();
    let pl = PUBLISHED_PLANES[0];
    let m = pole_vector(pl.i_deg.to_radians(), pl.node_deg.to_radians());
    let (q, p) = sys.laplace_qp(resonance_a(&sys, 3, 2));
    let sep = pole_separation_deg(m, pole_from_qp(q, p));
    assert!((sep - pl.sep_laplace).abs() < 0.5, "ours {sep}");
    assert!(sep > 2.0 * PLUTINO_THETA95_SCT25_DEG);
}

/// Laplace separations of every group (Tables 2-3). Ours vs published:
/// g+ 4.49/4.58, g− 9.86/10.24, 5:3 1.74/2.01, 7:4 0.44/0.49,
/// 2:1 0.89/0.62, 5:2 4.99/5.09. Largest gap 0.38° (g−); tolerance 0.5°.
#[test]
fn all_groups_laplace_separations() {
    let sys = SecularSystem::giant_planets();
    for pl in PUBLISHED_PLANES {
        let m = pole_vector(pl.i_deg.to_radians(), pl.node_deg.to_radians());
        let (q, p) = sys.laplace_qp(resonance_a(&sys, pl.resonance.0, pl.resonance.1));
        let sep = pole_separation_deg(m, pole_from_qp(q, p));
        assert!(
            (sep - pl.sep_laplace).abs() < 0.5,
            "{}: ours {sep} published {}",
            pl.label,
            pl.sep_laplace
        );
    }
}

/// ν18 (B(a) = s8): published "a ≈ 40.3 au" (§3); ours 40.53 au. The paper
/// quotes one decimal and "≈"; tolerance 0.3 au (< 1%).
#[test]
fn nu18_location() {
    let sys = SecularSystem::giant_planets();
    let a = sys
        .secular_resonance_a(sys.neptune_mode(), 35.0, 45.0)
        .expect("nu18 bracketed");
    assert!((a - PUBLISHED_NU18_A_AU).abs() < 0.3, "ours {a}");
}

/// vMF θ95% for N = 446, γ = 31.5: published 1.19° (Table 1). Monte Carlo
/// 95th percentile from 2000 samples: its own scatter is ~2%; tolerance 5%.
#[test]
fn vmf_theta95() {
    let mut rng = StdRng::seed_from_u64(1);
    let th = vmf_theta95_monte_carlo(PLUTINO_N, PLUTINO_GAMMA_VMF, 2000, &mut rng);
    assert!(
        (th / PLUTINO_THETA95_VMF_DEG - 1.0).abs() < 0.05,
        "ours {th}"
    );
}

/// SCT25 on a synthetic N = 446 survey: recovers γ (truth 26.4) to 20%,
/// while the plain vMF γ is biased high (the paper's 31.5 vs 26.4,
/// Table 1). θ95% published 2.04° (Table 2); ours ≈ 1.8° (ratio ≈ 0.88)
/// because a pure latitude cut puts every object near the plane, where each
/// constrains one tilt direction. Asserted band 1.5°-2.2°.
#[test]
fn sct25_theta95_plutinos() {
    let model = plutino_survey();
    let mut rng = StdRng::seed_from_u64(7);
    let obs = simulate_survey(&model, PLUTINO_N, &mut rng);
    let fit = sct25_fit(&obs);
    let biased = vmf_fit(&obs);
    assert!(
        (fit.gamma / PLUTINO_GAMMA_SCT25 - 1.0).abs() < 0.2,
        "gamma {}",
        fit.gamma
    );
    assert!(biased.gamma > fit.gamma, "vMF gamma {}", biased.gamma);
    assert!(pole_separation_deg(fit.pole(), model.true_pole) < 2.5);
    let th = sct25_theta95_deg(&fit, &obs);
    assert!(th > 1.5 && th < 2.2, "theta95 {th}");
}

/// LSST forecast (§5): 11.7× more Plutinos shrink θ95% by ≈ 3.4. Ours from
/// refitting simulated N = 446 and N = 5220 surveys: ≈ 3.4; tolerance 15%
/// (single realisations, θ95% scatter ~5% each).
#[test]
fn lsst_shrink() {
    let model = plutino_survey();
    let mut rng = StdRng::seed_from_u64(11);
    let small = simulate_survey(&model, PLUTINO_N, &mut rng);
    let big = simulate_survey(&model, LSST_PLUTINO_N, &mut rng);
    let ts = sct25_theta95_deg(&sct25_fit(&small), &small);
    let tb = sct25_theta95_deg(&sct25_fit(&big), &big);
    let shrink = ts / tb;
    assert!(
        (shrink / PUBLISHED_LSST_SHRINK - 1.0).abs() < 0.15,
        "shrink {shrink}"
    );
}

/// Bookkeeping, not a model: σ_est = arcsin γ^(−1/2) (§2) against the
/// σ_est column of Tables 2-3. γ is printed to 0.1, so the largest
/// discrepancy (γ = 17.1: 13.99° vs 13.8°) is within 0.2°.
#[test]
fn sigma_from_gamma_bookkeeping() {
    for (g, s) in PUBLISHED_GAMMA_SIGMA {
        let ours = rayleigh_width_deg(g);
        assert!((ours - s).abs() < 0.2, "gamma {g}: {ours} vs {s}");
    }
}

/// Paper-scale average of SCT25 θ95% over 20 synthetic N = 446 surveys
/// (~6 s release). Same band as the single-survey test.
#[test]
fn sct25_theta95_plutinos_ensemble() {
    let model = plutino_survey();
    let mut rng = StdRng::seed_from_u64(99);
    let n = 20;
    let mean = (0..n)
        .map(|_| {
            let obs = simulate_survey(&model, PLUTINO_N, &mut rng);
            sct25_theta95_deg(&sct25_fit(&obs), &obs)
        })
        .sum::<f64>()
        / n as f64;
    println!("mean theta95 {mean:.3} deg (published {PLUTINO_THETA95_SCT25_DEG})");
    assert!(mean > 1.5 && mean < 2.2, "mean theta95 {mean}");
}
