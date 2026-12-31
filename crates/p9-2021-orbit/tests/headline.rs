//! Headline numbers of Brown & Batygin (2021), arXiv:2108.09868, against
//! the published values.
//!
//! 1. Clustering significance, 99.6% (Section 3): computed from the paper's
//!    11-object sample and the BB19 detection-ensemble bias built from the
//!    MPC TNO list as archived on 2021-08-28. A documented miss: see
//!    `clustering_significance`.
//! 2. Orbit posterior (Section 4.5): computed by re-running the paper's GP
//!    emulator and MCMC on its published Table 2 likelihoods.

use p9_2021_orbit::bias::{
    discoveries, sample_biases, sheppard_counts, weighted_ensemble, BiasConfig, BB19_CUTOFF,
    BB21_CUTOFF,
};
use p9_2021_orbit::published_grid::{
    orbit_posterior, EmulatorForm, OrbitPosterior, PosteriorConfig, SemiMajorAxisPrior,
};
use p9_2021_orbit::sample::BB21_SAMPLE;
use p9_2021_orbit::statistical_measures::{
    bb21_clustering_significance, Bb21Significance, BB21_ITERATIONS, BB21_PUBLISHED_CONFIDENCE,
    BB21_SIGMA_I_DEG,
};
use p9_core::constants::DEG2RAD;

fn significance(config: BiasConfig) -> Bb21Significance {
    let (ensemble, _) = weighted_ensemble(&discoveries(BB21_CUTOFF), &config);
    let maps = sample_biases(&BB21_SAMPLE, &ensemble, &config);
    bb21_clustering_significance(
        &BB21_SAMPLE,
        &maps,
        BB21_SIGMA_I_DEG * DEG2RAD,
        BB21_ITERATIONS,
        2021,
    )
}

/// Published 0.4% chance (99.6% confidence); the model gives 0.94%
/// (99.06%). Seeded, so the value is pinned to its Monte Carlo standard
/// error at 10^6 draws (sqrt(p/N) = 1e-4) with room for cross-platform
/// floating point.
///
/// The miss (p 2.3x the published one; 2.35 sigma against 2.65 sigma) is
/// larger than any one of the readings below moves it, so it is not an
/// interpretation choice: across the documented ambiguities the model
/// stays at p = 0.007-0.013 (single-opposition discoveries kept: 0.0072;
/// BB19's printed Sheppard weight 10: 0.0106; no latitude correction:
/// 0.0125; time-weighted siblings: 0.0085; ellipsoid reading: 0.016). What
/// would close it is the authors' own bias maps B_j, which are not
/// published: in particular their discovery positions and magnitudes come
/// from the MPC observation records, where ours are propagated from the
/// orbit and computed from H, and Brown (2017)'s refit latitude
/// distribution is not printed.
#[test]
fn clustering_significance() {
    let s = significance(BiasConfig::paper());
    eprintln!("BB21 significance: {s:?}");
    let p_published = 1.0 - BB21_PUBLISHED_CONFIDENCE;
    assert!(
        (s.p_distance - 0.0094).abs() < 0.0005,
        "model chance {:.4} moved from its recorded 0.0094",
        s.p_distance
    );
    // The documented miss: more than twice the published chance.
    assert!(s.p_distance > 2.0 * p_published);
    // The real average sits far outside the bias-only centroid in the
    // clustered direction (varpi ~ 58 deg), as the paper's Figure 1 shows.
    let lon = s.observed_mean[1].atan2(s.observed_mean[0]) / DEG2RAD;
    assert!((50.0..70.0).contains(&lon), "mean varpi direction {lon}");
    let bias_pull = (s.random_centroid[0].powi(2) + s.random_centroid[1].powi(2)).sqrt();
    assert!(bias_pull < 0.1, "bias alone moves the mean by {bias_pull}");
}

/// The ensemble check BB19 print: 362 discoveries (a > 40, r > 30 AU,
/// |beta| > 5 deg, non-DECam) as of 2018-07-01, 35 of them beyond 50 AU.
/// From the 2021 archive (the 2018 list is not archived as data) with
/// single-opposition objects kept: 357 (1.4% low) and 27 (23% low; the
/// published ratio 10 +/- 2 against our 13.2). Requiring two oppositions
/// gives 305 and 22, so BB19's count evidently did not.
#[test]
fn bb19_ensemble_counts() {
    let d = discoveries(BB19_CUTOFF);
    let all_opps = BiasConfig {
        min_oppositions: 1,
        ..BiasConfig::paper()
    };
    let (all, distant) = sheppard_counts(&d, &all_opps);
    eprintln!("BB19 ensemble counts: {all} / {distant} (published 362 / 35)");
    assert!((all as f64 - 362.0).abs() / 362.0 < 0.03, "all = {all}");
    assert_eq!(distant, 27);
}

fn show(label: &str, p: &OrbitPosterior) {
    let f = |x: &p9_2021_orbit::published_grid::Percentiles| {
        format!("{:.2} +{:.2} -{:.2}", x.p50, x.p84 - x.p50, x.p50 - x.p16)
    };
    eprintln!(
        "{label}: n={} acc={:.2} ell={:?} noise={:.2} loo_rms={:.2}\n  m {}\n  a {}\n  e {}\n  i {}\n  q {}\n  Q {}\n  varpi9 {}\n  Omega9 {}",
        p.n_samples,
        p.acceptance,
        p.length_scales,
        p.noise_sd,
        p.loo_rms,
        f(&p.mass),
        f(&p.a),
        f(&p.e),
        f(&p.i_deg),
        f(&p.q),
        f(&p.aphelion),
        f(&p.varpi_deg),
        f(&p.omega_deg)
    );
}

/// `median` within `k` published one-sided 1-sigma intervals of the
/// published median (the side the miss falls on).
fn within_sigma(name: &str, median: f64, published: (f64, f64, f64), k: f64) {
    let (mid, plus, minus) = published;
    let sigma = if median >= mid { plus } else { minus };
    let z = (median - mid) / sigma;
    eprintln!("  {name}: {median:.2} vs {mid} (+{plus}/-{minus}): {z:+.2} sigma");
    assert!(
        z.abs() < k,
        "{name} median {median:.2} is {z:+.2} sigma from {mid}"
    );
}

/// Uniform a9 prior (the paper's adopted posterior): m9 = 6.2 +2.2/-1.3,
/// a9 = 380 +140/-80 AU, i9 = 16 +/- 5 deg, q9 = 300 +85/-60 AU, aphelion
/// 460 +200/-110 AU.
///
/// Tolerance: half a published 1-sigma interval on the median. The
/// unpublished emulator choices (the artificial low-likelihood points, the
/// prior box, the fourth input's reading) move our medians by up to that
/// much (a9 413-477 AU across them), and Table 2 rounds ln L to 0.1. This is
/// loose by the ledger's rule (about 18% on a9), and is labelled so.
#[test]
fn orbit_posterior_uniform_prior() {
    let p = orbit_posterior(&PosteriorConfig {
        emulator: EmulatorForm::PerihelionAu,
        ..PosteriorConfig::quick(SemiMajorAxisPrior::Uniform)
    });
    show("uniform prior", &p);
    within_sigma("m9", p.mass.p50, (6.2, 2.2, 1.3), 0.5);
    within_sigma("a9", p.a.p50, (380.0, 140.0, 80.0), 0.5);
    within_sigma("i9", p.i_deg.p50, (16.0, 5.0, 5.0), 0.5);
    within_sigma("q9", p.q.p50, (300.0, 85.0, 60.0), 0.5);
    within_sigma("aphelion", p.aphelion.p50, (460.0, 200.0, 110.0), 0.5);
}

/// Cluster-scattering a9 prior (the paper's Figure 8): m9 = 6.9 +2.6/-1.6,
/// a9 = 460.7 +178.8/-103.3 AU, i9 = 15.6 +5.2/-5.4 deg, e9 = 0.3 +/- 0.1,
/// varpi9 = 246.7 +15.1/-13.4 deg, Omega9 = 96.9 +17.3/-15.5 deg. Same
/// tolerance; the orientation medians are of the emulated best orientation
/// (the angular likelihood maps are unpublished), so only their medians are
/// compared.
///
/// a9 and e9 miss it: 583 AU (+0.69 sigma) and 0.37 (+0.7 sigma). Our
/// emulated likelihood falls off more slowly beyond a9 ~ 500 AU than the
/// paper's, which the Frechet prior (peaking near 900 AU) amplifies; the
/// uniform prior hides most of it. The shape there is set by the
/// unpublished artificial points and prior box (we cut a9 at 1100 AU), so
/// these two are pinned to the model's value, within 1 sigma.
#[test]
fn orbit_posterior_cluster_prior() {
    let p = orbit_posterior(&PosteriorConfig {
        emulator: EmulatorForm::PerihelionAu,
        ..PosteriorConfig::quick(SemiMajorAxisPrior::ClusterScattering)
    });
    show("cluster prior", &p);
    within_sigma("m9", p.mass.p50, (6.9, 2.6, 1.6), 0.5);
    within_sigma("i9", p.i_deg.p50, (15.6, 5.2, 5.4), 0.5);
    within_sigma("varpi9", p.varpi_deg.p50, (246.7, 15.1, 13.4), 0.5);
    within_sigma("Omega9", p.omega_deg.p50, (96.9, 17.3, 15.5), 0.5);
    within_sigma("a9 (recorded miss)", p.a.p50, (460.7, 178.8, 103.3), 1.0);
    within_sigma("e9 (recorded miss)", p.e.p50, (0.3, 0.1, 0.1), 1.0);
    assert!((p.a.p50 - 583.0).abs() < 15.0, "a9 median {}", p.a.p50);
    assert!((p.e.p50 - 0.37).abs() < 0.02, "e9 median {}", p.e.p50);
}

/// Read literally, the fourth length-scale bound (1-100) on q' (range about
/// 0.3) leaves the emulator flat in e9, and the e9 posterior is its prior
/// (proportional to e9 on [0, 0.8], median 0.8/sqrt(2) = 0.566), against the
/// paper's 0.3 +/- 0.1. This is why the posterior tests use q9 in AU for the
/// bound's "AU".
#[test]
fn literal_q_prime_bound_cannot_resolve_e9() {
    let p = orbit_posterior(&PosteriorConfig {
        emulator: EmulatorForm::Paper,
        ..PosteriorConfig::quick(SemiMajorAxisPrior::Uniform)
    });
    show("literal q' bound", &p);
    assert!((p.e.p50 - 0.566).abs() < 0.03, "e9 median {}", p.e.p50);
    assert!(p.length_scales[3] >= 1.0);
}

/// The paper's chain length (100 walkers x 20,890 steps, burn-in 260,
/// thin 42) for both priors.
#[test]
#[ignore]
fn orbit_posterior_paper_chain() {
    for prior in [
        SemiMajorAxisPrior::Uniform,
        SemiMajorAxisPrior::ClusterScattering,
    ] {
        let t = std::time::Instant::now();
        let p = orbit_posterior(&PosteriorConfig {
            emulator: EmulatorForm::PerihelionAu,
            ..PosteriorConfig::paper(prior)
        });
        show(&format!("{prior:?} (paper chain, {:?})", t.elapsed()), &p);
        within_sigma(
            "m9",
            p.mass.p50,
            if prior == SemiMajorAxisPrior::Uniform {
                (6.2, 2.2, 1.3)
            } else {
                (6.9, 2.6, 1.6)
            },
            0.5,
        );
    }
}
