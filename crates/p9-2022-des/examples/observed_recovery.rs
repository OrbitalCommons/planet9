use p9_2022_des::observed::run;
fn main() {
    let n = std::env::args()
        .nth(1)
        .map(|s| s.parse().unwrap())
        .unwrap_or(100000);
    let seed = std::env::args()
        .nth(2)
        .map(|s| s.parse().unwrap())
        .unwrap_or(2022);
    let start = std::time::Instant::now();
    println!("{}", serde_json::to_string_pretty(&run(n, seed)).unwrap());
    eprintln!("elapsed {:?}", start.elapsed());
}
