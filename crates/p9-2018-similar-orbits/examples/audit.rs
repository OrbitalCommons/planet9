use p9_2018_similar_orbits::clone_audit::audit;
fn main() {
    println!("{}", serde_json::to_string_pretty(&audit()).unwrap());
}
