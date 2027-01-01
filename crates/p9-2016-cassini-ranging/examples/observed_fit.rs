//! Three explicit conditional fits; none is the original INPOP15b solution.
use p9_2016_cassini_ranging::observed::{fit, FitConfig};
fn main() {
    let standard = fit(FitConfig::default());
    let balanced = fit(FitConfig {
        equal_group_weight: true,
        ..FitConfig::default()
    });
    let earlier = fit(FitConfig {
        through_year: Some(2014.4),
        ..FitConfig::default()
    });
    println!("{}",serde_json::to_string_pretty(&serde_json::json!({"equal_points":standard,"equal_groups":balanced,"through_2014_4":earlier})).unwrap());
}
