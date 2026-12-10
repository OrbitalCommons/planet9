//! Workspace synthesis: computed models and explicitly identified archived runs.
mod cassini_sky;
mod census;
mod four_numbers;
mod null_search;
mod reach;
use serde_json::{Value, json};
pub fn export(papers: &Value) -> Value {
    json!({"reach": reach::export(), "four_numbers": four_numbers::export(papers),
        "census": census::export(), "null_search": null_search::export(),
        "cassini_sky": cassini_sky::export()})
}
