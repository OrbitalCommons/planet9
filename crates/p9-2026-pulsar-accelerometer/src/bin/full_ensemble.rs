use p9_2026_pulsar_accelerometer::ensemble::run;
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let draws = args.get(1).map(|s| s.parse().unwrap()).unwrap_or(100_000);
    let sky = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(512);
    let seed = args.get(4).map(|s| s.parse().unwrap()).unwrap_or(20261231);
    rayon::ThreadPoolBuilder::new()
        .num_threads(6)
        .build_global()
        .unwrap();
    let report = run(draws, sky, seed);
    let json = serde_json::to_string_pretty(&report).unwrap();
    if let Some(path) = args.get(3) {
        std::fs::write(path, json).unwrap();
    }
    for m in &report.models {
        println!(
            "{} mean {:?}; covariance {:?}; sky {:?}",
            m.name, m.mean, m.covariance, m.sky_quantiles
        );
    }
    println!(
        "Three-potential envelope {:?}; observer-only reaches {:?}; posterior draws {}",
        report.conservative_envelope, report.observer_only_reaches_pc, report.posterior_draws
    );
}
