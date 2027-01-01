//! Run one coagulation calculation and print r_max(t), the mass budget and
//! the step statistics at logarithmically spaced times.
//!
//! Usage: `run <a_au> <r0_cm> <b> <q> <t_end_yr> [delta] [seed] [r_min_cm]
//! [outputs_per_decade] [threads] [tol]`, e.g. the fiducial case at δ = 2:
//! `cargo run --release -p p9-2015-super-earths --example run -- 125 1 1.125 3.5 1e10 2`.
use p9_2015_super_earths::coag::{Config, Sim, YEAR_S};
use p9_2015_super_earths::earth_mass_g;

fn main() {
    let args: Vec<f64> = std::env::args()
        .skip(1)
        .map(|s| s.parse().expect("number"))
        .collect();
    let mut cfg = Config::paper(args[0], args[1], args[2], args[3]);
    let t_end = args[4];
    if let Some(&d) = args.get(5) {
        cfg.delta = d;
    }
    if let Some(&s) = args.get(6) {
        cfg.seed = s as u64;
    }
    if let Some(&r) = args.get(7) {
        cfg.r_min_cm = r;
    }
    let step_div = args.get(8).copied().unwrap_or(4.0);
    if let Some(&t) = args.get(9) {
        cfg.threads = t as usize;
    }
    if let Some(&t) = args.get(10) {
        cfg.tol = t;
    }
    let start = std::time::Instant::now();
    let mut sim = Sim::new(cfg);
    let mut next: f64 = 1.0e3;
    while sim.t_yr() < t_end * (1.0 - 1.0e-9) {
        sim.run_until(next.min(t_end));
        println!(
            "t={:9.3e} yr rmax={:10.4e} km  grid={:6.3} Me lost={:6.3} Me ledger={:9.2e} e_rel={:8.2} n>1000km={:4} steps={} rej={} lim={:?} dt={:.2e}yr nb={} wall={:.0}s",
            sim.t_yr(),
            sim.r_max_cm() / 1.0e5,
            sim.grid_mass() / earth_mass_g(),
            sim.lost_mass() / earth_mass_g(),
            sim.ledger() / earth_mass_g(),
            sim.history.last().map_or(0.0, |s| s.e_small_rel),
            sim.count_larger_than(1.0e8),
            sim.steps,
            sim.rejects,
            sim.limiter,
            sim.last_dt / YEAR_S,
            sim.batches().len(),
            start.elapsed().as_secs_f64()
        );
        next *= 10.0_f64.powf(1.0 / step_div);
    }
}
