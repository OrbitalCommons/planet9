use p9_2026_pulsar_accelerometer::ensemble::{run, Report};
use p9_2026_pulsar_accelerometer::{coverage_quantiles, local_mass_reach_pc, BASELINES};
use std::sync::OnceLock;

fn archived() -> &'static Report {
    static REPORT: OnceLock<Report> = OnceLock::new();
    REPORT.get_or_init(|| serde_json::from_str(include_str!("../data/million-draw.json")).unwrap())
}
fn limit(index: usize, published: f64) {
    let r = archived();
    assert_eq!(
        (r.draws, r.sky_points, r.posterior_draws),
        (1_000_000, 2048, 4096)
    );
    let ours = r.conservative_envelope[index];
    // Retain the pre-deepening 5% comparison tolerance; do not widen it.
    assert!(
        (ours / published - 1.).abs() < 0.05,
        "ours {ours}, paper {published}, ratio {}",
        ours / published
    );
}
fn reach(index: usize, published: f64) {
    let r = archived();
    let ours = r.observer_only_reaches_pc[index];
    // Retain the previous 3% Table-II comparison tolerance.
    assert!(
        (ours / published - 1.).abs() < 0.03,
        "ours {ours}, paper {published}, ratio {}",
        ours / published
    );
    assert!((ours - local_mass_reach_pc(10., r.conservative_envelope[index])).abs() < 1e-12);
}
#[test]
fn median_sky_limit() {
    limit(0, 0.198);
}
#[test]
fn seventy_five_percent_sky_limit() {
    limit(1, 0.262);
}
#[test]
fn least_favorable_sky_limit() {
    limit(2, 0.693);
}
#[test]
fn median_ten_solar_mass_reach() {
    reach(0, 0.391);
}
#[test]
fn seventy_five_percent_ten_solar_mass_reach() {
    reach(1, 0.338);
}
#[test]
fn least_favorable_ten_solar_mass_reach() {
    reach(2, 0.209);
}

#[test]
fn reduced_end_to_end_run_tracks_million_draw_result() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(6)
        .build()
        .unwrap();
    let reduced = pool.install(|| run(100_000, 512, 20261231));
    for (small, large) in reduced
        .conservative_envelope
        .into_iter()
        .zip(archived().conservative_envelope)
    {
        // Sampling/sky-grid regression bound; NOT the paper comparison tolerance.
        assert!((small - large).abs() < 0.015, "{small} versus {large}");
    }
    for (small, large) in reduced.models.iter().zip(&archived().models) {
        for (a, b) in small.mean.iter().zip(large.mean) {
            assert!((a - b).abs() < 0.015);
        }
        for i in 0..26 {
            for j in 0..26 {
                if i != j && small.name != "McMillan2017" {
                    assert_eq!(small.source_covariance[i][j], 0.);
                }
            }
        }
    }
}

#[test]
fn component_uncertainties_match_but_table_i_means_are_not_exactly_replicated() {
    for (model, (_, sigma)) in archived().models.iter().zip(BASELINES) {
        for (i, paper) in sigma.into_iter().enumerate() {
            assert!((model.covariance[i][i].sqrt() / paper - 1.).abs() < 0.05);
        }
    }
    // Concrete remaining mismatch, not hidden by six passing headline comparisons:
    // MW2014 X is near zero here, rather than Table I's -0.072 microarcsec/year.
    assert!((archived().models[0].mean[0] - BASELINES[0].0[0]).abs() > 0.05);
    assert!(archived().models[0].correlation[0][1] < -0.5);
}

#[test]
fn old_diagonal_approximation_still_misses_all_six_headlines() {
    for ((old, published), paper_reach) in coverage_quantiles(20_000)
        .into_iter()
        .zip([0.198, 0.262, 0.693])
        .zip([0.391, 0.338, 0.209])
    {
        assert!((old / published - 1.).abs() > 0.05);
        assert!((local_mass_reach_pc(10., old) / paper_reach - 1.).abs() > 0.03);
    }
}
