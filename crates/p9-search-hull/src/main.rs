use p9_search_hull::build_dataset;

fn main() {
    let dataset = build_dataset();
    let json = serde_json::to_string_pretty(&dataset).expect("serialize");
    std::fs::write("figures/search_hull.json", &json).expect("write figures/search_hull.json");
    let v: serde_json::Value = serde_json::from_str(&json).unwrap();
    let s = &v["summary"];
    let n = &s["nu_weighted"];
    eprintln!(
        "wrote figures/search_hull.json  (excluded {:.0}%, residual {:.0}%, space-reachable residual {:.0}%; nu-weighted: excluded {:.0}%, residual {:.0}%, reachable {:.0}%)",
        100.0 * s["excluded_prob"].as_f64().unwrap(),
        100.0 * s["residual_prob"].as_f64().unwrap(),
        100.0 * s["residual_space_reachable_prob"].as_f64().unwrap(),
        100.0 * n["excluded_prob"].as_f64().unwrap(),
        100.0 * n["residual_prob"].as_f64().unwrap(),
        100.0 * n["residual_space_reachable_prob"].as_f64().unwrap()
    );
}
