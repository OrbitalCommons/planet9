//! Computed reduced coagulation history; published comparisons are from
//! Kenyon & Bromley (2015), arXiv:1501.05659v2, Sections 4.1.1–4.1.2.

use p9_2015_super_earths::coag::{Config, Sim};
use serde_json::{Value, json};

pub fn export() -> Value {
    // Same reduced fiducial experiment as the crate's first_runaway test.
    let mut config = Config::paper(125.0, 1.0, 9.0 / 8.0, 3.5);
    config.delta = 2.0;
    config.threads = 2;
    let end_myr = 60.0;
    let mut sim = Sim::new(config);
    sim.run_until(end_myr * 1e6);
    let growth: Vec<Value> = sim
        .history
        .iter()
        .map(|s| json!({"time_myr":s.t_yr / 1e6,"radius_km":s.r_max_cm / 1e5}))
        .collect();
    // Published milestones, not a sampled paper growth curve.
    let published = [(0.01, 1.0), (1.0, 3.0), (10.0, 30.0)];
    let milestones: Vec<Value> = published
        .iter()
        .map(|&(r, t)| {
            json!({"radius_km":r,"published_time_myr":t,
            "time_myr":sim.time_to_reach(r*1e5).expect("growth milestone reached")/1e6})
        })
        .collect();
    let time_1km = sim.time_to_reach(1e5).expect("one km reached") / 1e6;
    json!({
        "growth":growth,"milestones":milestones,"time_1km_myr":time_1km,
        "published_time_1km_myr":3.0,"time_ratio":time_1km / 3.0,
        "radius_target_km":1.0,"run_end_myr":end_myr,
        "ring_au":sim.cfg.a_au,"mass_spacing":sim.cfg.delta,
        "published_mass_spacing":2.0_f64.powf(0.25),
        "published_formation_time_gyr":[1.0,3.0],
        "scope":"recomputed first 60 Myr, coarse mass spacing; not a super-Earth formation run"
    })
}
