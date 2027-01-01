use p9_2021_des_catalog::replay::run;
fn main() {
    let a: Vec<_> = std::env::args().collect();
    let n = a.get(1).map_or(100_000, |v| v.parse().unwrap());
    let seed = a.get(2).map_or(2021, |v| v.parse().unwrap());
    let t = std::time::Instant::now();
    let result = run(n, 100_000, seed);
    println!("{}", serde_json::to_string_pretty(&result).unwrap());
    eprintln!("elapsed_seconds={:.3}", t.elapsed().as_secs_f64());
}
