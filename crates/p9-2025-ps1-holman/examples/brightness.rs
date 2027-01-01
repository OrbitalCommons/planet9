use p9_2025_ps1_holman::exclusion::{predict, summarize};
use p9_2025_ps1_holman::survey_model::Ps1CatalogueSurvey;
fn main() {
    println!(
        "{}",
        serde_json::to_string_pretty(&summarize(&predict(&Ps1CatalogueSurvey::default()))).unwrap()
    );
}
