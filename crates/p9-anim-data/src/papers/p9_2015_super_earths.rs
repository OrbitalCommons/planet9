//! Computed reduced coagulation history; published comparisons are from
//! Kenyon & Bromley (2015), arXiv:1501.05659v2, Sections 4.1.1–4.1.2.

use crate::archive;
use serde::Deserialize;
use serde_json::{Value, json};

const ARCHIVE: &str = include_str!("../../data/p9-2015-super-earths/first_60myr.json");

#[derive(Deserialize)]
struct History {
    ring_au: f64,
    mass_spacing: f64,
    run_end_myr: f64,
    growth: Vec<Point>,
}

#[derive(Deserialize)]
struct Point {
    time_yr: f64,
    radius_cm: f64,
}

pub fn export() -> Value {
    let run: History = archive::result(ARCHIVE);
    let time_to_reach = |radius_cm| {
        run.growth
            .iter()
            .find(|s| s.radius_cm >= radius_cm)
            .expect("growth milestone reached")
            .time_yr
            / 1e6
    };
    let growth: Vec<Value> = run
        .growth
        .iter()
        .map(|s| json!({"time_myr":s.time_yr / 1e6,"radius_km":s.radius_cm / 1e5}))
        .collect();
    // Published milestones, not a sampled paper growth curve.
    let published = [(0.01, 1.0), (1.0, 3.0), (10.0, 30.0)];
    let milestones: Vec<Value> = published
        .iter()
        .map(|&(r, t)| {
            json!({"radius_km":r,"published_time_myr":t,
            "time_myr":time_to_reach(r*1e5)})
        })
        .collect();
    let time_1km = time_to_reach(1e5);
    json!({
        "growth":growth,"milestones":milestones,"time_1km_myr":time_1km,
        "published_time_1km_myr":3.0,"time_ratio":time_1km / 3.0,
        "radius_target_km":1.0,"run_end_myr":run.run_end_myr,
        "ring_au":run.ring_au,"mass_spacing":run.mass_spacing,
        "published_mass_spacing":2.0_f64.powf(0.25),
        "published_formation_time_gyr":[1.0,3.0],
        "archived":{"rerun":false},
        "scope":"archived first 60 Myr, paper mass spacing; not a super-Earth formation run"
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::archive::regenerate::{Spec, check_or_write};
    use p9_2015_super_earths::coag::{Config, Sim};

    #[test]
    #[ignore = "60 Myr at the paper mass spacing, about 35 seconds on six threads"]
    fn regenerate_first_growth_archive() {
        let spec = Spec {
            paper_crate: "p9-2015-super-earths",
            file: "first_60myr.json",
            test: "papers::p9_2015_super_earths::tests::regenerate_first_growth_archive",
            inputs: json!({"a_au":125.0,"r0_cm":1.0,"b":9.0/8.0,"q":3.5,
                           "delta":2_f64.powf(0.25),"seed":1,"tol":1.0,"end_years":60e6}),
            crate_pool_threads: Some(6),
            count_tolerance: 0,
        };
        check_or_write(spec, ARCHIVE, || {
            let config = Config::paper(125.0, 1.0, 9.0 / 8.0, 3.5);
            let mut sim = Sim::new(config);
            sim.run_until(60e6);
            json!({"ring_au":sim.cfg.a_au,"mass_spacing":sim.cfg.delta,"run_end_myr":60.0,
                   "growth":sim.history.iter().map(|s|json!({"time_yr":s.t_yr,
                       "radius_cm":s.r_max_cm})).collect::<Vec<_>>()})
        });
    }
}
