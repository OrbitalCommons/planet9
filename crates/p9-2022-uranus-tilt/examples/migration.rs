//! Run independently computed migrating-planet forcing; JSON goes to stdout.
use p9_2022_uranus_tilt::migration::{initial, integrate, Config};
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|s| s == "--initial") {
        let rows: Vec<_> = initial()
            .iter()
            .map(|p| {
                [
                    p.mass,
                    p.state.pos.x,
                    p.state.pos.y,
                    p.state.pos.z,
                    p.state.vel.x,
                    p.state.vel.y,
                    p.state.vel.z,
                ]
            })
            .collect();
        println!("{}", serde_json::to_string(&rows).unwrap());
        return;
    }
    let mut cfg = Config::default();
    if let Some(v) = args.first() {
        cfg.max_step_yr = v.parse().expect("step in years");
    }
    if let Some(v) = args.get(1) {
        cfg.migration_tau_yr = v.parse().expect("tau in years");
    }
    if let Some(v) = args.get(2) {
        cfg.duration_yr = v.parse().expect("duration in years");
    }
    let start = std::time::Instant::now();
    let run = integrate(cfg);
    eprintln!(
        "{}: {:.3} Myr, peak {:?}, {:.2} seconds",
        run.status,
        run.completed_yr / 1e6,
        run.peak_deg,
        start.elapsed().as_secs_f64()
    );
    println!("{}", serde_json::to_string(&run).unwrap());
}
