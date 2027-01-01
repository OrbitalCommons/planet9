use p9_2025_planet_y::estimator::results;

fn main() {
    println!(
        "{}",
        serde_json::to_string_pretty(&results()).unwrap()
    );
}
