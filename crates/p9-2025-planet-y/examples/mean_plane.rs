fn main() {
    println!(
        "{}",
        serde_json::to_string_pretty(&p9_2025_planet_y::estimator::results()).unwrap()
    );
}
