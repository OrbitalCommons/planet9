use p9_2016_cowan_thermal::flux_trace::audit;
fn main() {
    println!("{}", serde_json::to_string_pretty(&audit()).unwrap());
}
