use p9_2025_stacking::metadata::forecast;
fn main() {
    println!("{}", serde_json::to_string_pretty(&forecast()).unwrap());
}
