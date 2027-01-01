use p9_2016_commensurabilities::integration::{
    integrate, paper_alternative, paper_nominal_planet, RunOptions, SIX,
};
use serde_json::json;
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let mode = args.get(1).map(String::as_str).unwrap_or("baseline");
    let mut o = RunOptions::default();
    match mode {
        "prefix" => o.t_myr = 1.,
        "long" => o.t_myr = 60.,
        "paper-duration" => o.t_myr = 200.,
        "half-step" => o.dt_days = 1500.,
        "quarter-step" => o.dt_days = 750.,
        "eighth-step" => o.dt_days = 375.,
        "paper-phase" => o.planet = paper_nominal_planet(),
        "orbit-a" => o.planet = paper_alternative(true),
        "orbit-b" => o.planet = paper_alternative(false),
        "baseline" => {}
        _ => panic!("unknown fixed audit mode"),
    }
    let start = std::time::Instant::now();
    let tracks = std::thread::scope(|s| {
        let hs: Vec<_> = SIX
            .iter()
            .map(|&name| {
                let o = &o;
                s.spawn(move || integrate(name, o))
            })
            .collect();
        hs.into_iter()
            .map(|h| h.join().unwrap())
            .collect::<Vec<_>>()
    });
    let rows:Vec<_>=tracks.iter().map(|t|json!({"name":t.name,"a_excursion":t.excursion(),"unstable_myr":t.unstable_myr(),"lost_myr":t.lost_myr,"unresolved":t.unresolved,"max_i_deg":t.i_deg.iter().copied().fold(0.,f64::max),"min_q_au":t.q_au.iter().copied().fold(f64::INFINITY,f64::min)})).collect();
    println!("{}",serde_json::to_string_pretty(&json!({"mode":mode,"t_myr":o.t_myr,"dt_days":o.dt_days,"planet":o.planet,"elapsed_seconds":start.elapsed().as_secs_f64(),"objects":rows})).unwrap());
}
