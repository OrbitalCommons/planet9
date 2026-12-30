use p9_2024_panstarrs::combined_exclusion::compute_combined_from_population;
use p9_search_hull::build_dataset;
use p9_space_strategy::prior::{PriorKind, sample};
use p9_space_strategy::report::{N_DRAWS, SEED};
use serde_json::{Value, json};
/// Brown, Holman & Batygin (2024), arXiv:2401.17977, combined searches.
const PUBLISHED_BROWN_2024: f64 = 0.785;
pub fn export(papers: &Value) -> Value {
    for name in [
        "p9-2021-ztf",
        "p9-2022-des",
        "p9-2024-panstarrs",
        "p9-2025-ps1-holman",
    ] {
        assert!(
            papers[name]["cumulative"].is_number(),
            "missing film gauge: {name}"
        );
    }
    let hull = serde_json::to_value(build_dataset()).unwrap();
    let draws = sample(PriorKind::Bb21, N_DRAWS, SEED);
    let strategy = draws.iter().map(|d| d.p_ground).sum::<f64>() / draws.len() as f64;
    let combined = compute_combined_from_population(4000, 2024);
    let notes = include_str!("../../../../REPRODUCTION_NOTES.md");
    let heading = notes
        .lines()
        .find(|s| s.starts_with("### 2. p9-2024-panstarrs"))
        .expect("combined-exclusion notes heading");
    let archived_notes: f64 = heading
        .split("computed ")
        .nth(1)
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    json!({"rows": [
        {"name":"Search hull", "fraction":hull["summary"]["excluded_prob"], "detail":"Five orbit studies • equal study weights • coverage hull"},
        {"name":"Shared population", "fraction":combined.combined, "detail":"BB21 population • ZTF + DES + PS1 • per-orbit OR"},
        {"name":"Space strategy", "fraction":strategy, "detail":"Oriented BB21 prior • ZTF + DES + PS1 • crowding"},
        {"name":"Published", "fraction":PUBLISHED_BROWN_2024, "detail":"Brown, Holman & Batygin (2024) • reported searches"}],
        "film_chain": [
            {"label":"ZTF", "fraction": papers["p9-2021-ztf"]["cumulative"]},
            {"label":"+ DES", "fraction": papers["p9-2022-des"]["cumulative"]},
            {"label":"+ PS1", "fraction": papers["p9-2024-panstarrs"]["cumulative"]},
            {"label":"+ PS1 stack", "fraction": papers["p9-2025-ps1-holman"]["cumulative"]}],
        "nu_weighted":hull["summary"]["nu_weighted"]["excluded_prob"],
        "population_n":4000, "population_seed":2024, "strategy_n":N_DRAWS,
        "historical_notes_fraction":archived_notes,
        "historical_notes_source":"REPRODUCTION_NOTES.md, section 2 (archived comparison; not a fresh computation)"})
}
