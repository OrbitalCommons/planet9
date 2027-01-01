//! Compare first-runaway resolution and stirring, never the unrun full cascade.
//! Usage: resolution_audit <out_dir> <before|after>
use p9_2015_super_earths::coag::{Config, Sim};
use std::fs::{self, File};
use std::io::Write;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let directory = &args[1];
    let label = &args[2];
    fs::create_dir_all(directory).unwrap();
    let mut cases = vec![
        (2.0, 1, 1.0),
        (2_f64.sqrt(), 1, 1.0),
        (2_f64.powf(0.25), 1, 1.0),
    ];
    if label == "after" {
        cases.extend([
            (2_f64.powf(0.25), 2, 1.0),
            (2_f64.powf(0.25), 3, 1.0),
            (2_f64.powf(0.25), 1, 0.5),
        ]);
    }
    println!("label,delta,seed,tol,t_1km_myr,t_10km_myr,t_100km_myr,e_small_at_30km,rmax_60myr_km,steps,seconds");
    for (index, (delta, seed, tol)) in cases.into_iter().enumerate() {
        let mut config = Config::paper(125.0, 1.0, 9.0 / 8.0, 3.5);
        config.delta = delta;
        config.seed = seed;
        config.tol = tol;
        config.threads = 6;
        let start = std::time::Instant::now();
        let mut sim = Sim::new(config);
        sim.run_until(60e6);
        let milestone = |radius_cm| {
            sim.time_to_reach(radius_cm)
                .map(|t| format!("{:.9}", t / 1e6))
                .unwrap_or_default()
        };
        let erel = sim
            .history
            .iter()
            .find(|s| s.r_max_cm >= 3e6)
            .map(|s| format!("{:.9}", s.e_small_rel))
            .unwrap_or_default();
        let mut out = File::create(format!("{directory}/{label}-{index}.csv")).unwrap();
        writeln!(out, "time_yr,radius_cm,mass_g,e_small_rel").unwrap();
        for s in &sim.history {
            writeln!(
                out,
                "{:.12e},{:.12e},{:.12e},{:.12e}",
                s.t_yr, s.r_max_cm, s.mass_g, s.e_small_rel
            )
            .unwrap();
        }
        println!(
            "{label},{delta:.12},{seed},{tol},{},{},{},{erel},{:.9},{},{:.3}",
            milestone(1e5),
            milestone(1e6),
            milestone(1e7),
            sim.r_max_cm() / 1e5,
            sim.steps,
            start.elapsed().as_secs_f64()
        );
    }
}
