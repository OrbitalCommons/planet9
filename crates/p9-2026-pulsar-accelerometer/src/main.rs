use p9_2026_pulsar_accelerometer::ensemble::Report;
use p9_2026_pulsar_accelerometer::{coverage_quantiles, local_mass_reach_pc};
fn main() {
    let report: Report = serde_json::from_str(include_str!("../data/million-draw.json")).unwrap();
    let before = coverage_quantiles(100_000);
    println!(
        "Archived source-level run: {} joint draws, {} sky points, {} shared posterior models.",
        report.draws, report.sky_points, report.posterior_draws
    );
    for i in 0..3 {
        let paper = [0.198, 0.262, 0.693][i];
        let reach = [0.391, 0.338, 0.209][i];
        let ours = report.conservative_envelope[i];
        let distance = report.observer_only_reaches_pc[i];
        println!("{}% sky: published {paper}, before {:.6}, after {ours:.6}, ratio {:.6}, within 5% {}; 10 Msun reach: published {reach}, before {:.6}, after {distance:.6} pc, ratio {:.6}, within 3% {}",[50,75,100][i],before[i],ours/paper,(ours/paper-1.).abs()<=0.05,local_mass_reach_pc(10.,before[i]),distance/reach,(distance/reach-1.).abs()<=0.03);
    }
    for m in &report.models {
        println!(
            "{} fitted mean {:?}; component correlations {:?}",
            m.name, m.mean, m.correlation
        );
    }
    println!("Table-I means are not exactly recovered. See README for source-column ambiguities, potential normalization, the draw from the full McMillan chain, and convergence. Rerun with --bin full_ensemble or the ignored million_draw_source_ensemble test.");
}
