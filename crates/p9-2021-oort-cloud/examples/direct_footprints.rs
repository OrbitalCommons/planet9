//! Run one physical ensemble; writes the complete derived result on success.
use p9_2021_oort_cloud::footprints::{initial_population, integrate_population, DirectConfig};
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert!(
        args.len() >= 3,
        "usage: direct_footprints ioc|disk output.json [duration_gyr] [n]"
    );
    assert!(matches!(args[1].as_str(), "ioc" | "disk"));
    let mut c = DirectConfig::default();
    if let Some(t) = args.get(3) {
        c.duration_gyr = t.parse().unwrap();
    }
    if let Some(n) = args.get(4) {
        c.n_particles = n.parse().unwrap();
    }
    let initial = initial_population(&c, args[1] == "disk");
    let start = std::time::Instant::now();
    let result = integrate_population(&initial, &c, &args[1], |t| {
        eprintln!(
            "first chunk: {t:.3} Gyr; {:.1} s elapsed",
            start.elapsed().as_secs_f64()
        )
    });
    let temp = format!("{}.tmp", args[2]);
    serde_json::to_writer_pretty(std::fs::File::create(&temp).unwrap(), &result).unwrap();
    std::fs::rename(temp, &args[2]).unwrap();
    println!("{}: {} bodies admitted, {} late footprints, fraction {:?}, {} unresolved, {} boundary removals, {:.1} seconds",args[1],result.distinct_observable(),result.footprint_count(),result.anti_aligned_fraction(),result.unresolved,result.boundary_removed,result.elapsed_seconds);
}
