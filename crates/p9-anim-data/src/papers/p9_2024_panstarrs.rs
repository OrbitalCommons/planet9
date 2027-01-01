//! Original-population PS1 audit. The survey selection remains an aggregate
//! calibrated proxy; earlier published searches are an explicit input prior.
use p9_2024_panstarrs::combined_exclusion::{UpdatedParameters, compute_combined_from_population};
use p9_2024_panstarrs::population_audit::{
    PAPER_COMBINED, PAPER_LATER_TOTAL, PAPER_LINKED, PAPER_POPULATION, PAPER_QUALIFYING,
    PAPER_UNIQUE, predict, summarize,
};
use p9_2024_panstarrs::survey_model::Ps1Survey;
use serde_json::{Value, json};

pub fn export() -> Value {
    let rows = predict();
    let result = summarize(&rows);
    let legacy = compute_combined_from_population(3000, 2024);
    let survey = Ps1Survey::default();
    let orbit = UpdatedParameters::paper_values().to_p9_params();
    // Held-out outcomes are reference annotations only; predict() has already
    // finished and never reads either this report or the PS1 flag fixture.
    let validation: Value = serde_json::from_str(include_str!(
        "../../../p9-2024-panstarrs/data/validation.json"
    ))
    .unwrap();
    let sample: Vec<_> = rows.iter().step_by(125).collect();
    json!({
        "cumulative": result.combined,
        "before": result.prior_fraction,
        "ps1_total": result.expected_ps1,
        "ps1_unique": result.expected_unique,
        "remaining": 1.0-result.combined,
        "n": result.n,
        "population": sample,
        "legacy_cumulative": legacy.combined,
        "published": {
            "cumulative": PAPER_COMBINED,
            "n": PAPER_POPULATION,
            "qualifying": PAPER_QUALIFYING,
            "linked": PAPER_LINKED,
            "later_total": PAPER_LATER_TOTAL,
            "ps1_total": PAPER_LINKED as f64/PAPER_POPULATION as f64,
            "ps1_unique": PAPER_UNIQUE as f64/PAPER_POPULATION as f64,
        },
        "archive_ps1_fraction": validation["author_flags"]["ps1"].as_u64().unwrap() as f64 / result.n as f64,
        "validation": validation,
        "ps1": {"dec_limit_deg":survey.dec_limit_deg,"depth_v":survey.depth_limit,
                "n_epochs":survey.n_epochs,"linking_threshold":survey.linking_threshold},
        "orbit_mass":orbit.mass_earth,"orbit_a":orbit.a,
        "orbit_e":orbit.e,"orbit_i_deg":orbit.i.to_degrees(),
    })
}
