use p9_2023_small_spacecraft::integrated::compute;
fn main() {
    println!("{}", serde_json::to_string_pretty(&compute()).unwrap());
}
