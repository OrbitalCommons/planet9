use p9_viability::build_dataset;

fn main() {
    let json = serde_json::to_string_pretty(&build_dataset()).expect("serialize");
    std::fs::write("figures/viability.json", json).expect("write figures/viability.json");
    eprintln!("wrote figures/viability.json");
}
