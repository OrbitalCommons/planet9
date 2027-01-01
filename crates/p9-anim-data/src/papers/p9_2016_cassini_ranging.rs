//! Conditional later-data Cassini fit; not the original INPOP15b adjustment.
use crate::comparison::Comparison;
use p9_2016_cassini_ranging::observed::{FitConfig, fit};
use p9_2016_cassini_ranging::perturbation::favored_true_anomaly;
use p9_core::data::cassini::{CASSINI_NORMAL_POINTS, CassiniGroup};
use p9_core::data::ephemeris_constraint::{PREFERRED_TRUE_ANOMALY_DEG, brown_batygin_orbit};
use serde_json::{Value, json};

pub fn export() -> Value {
    let standard = fit(FitConfig::default());
    let balanced = fit(FitConfig {
        equal_group_weight: true,
        ..FitConfig::default()
    });
    let earlier = fit(FitConfig {
        through_year: Some(2014.4),
        ..FitConfig::default()
    });
    let observed: Vec<_> = [CassiniGroup::Navigation, CassiniGroup::Titan, CassiniGroup::GrandFinale]
        .iter().map(|&group| {
            let rows: Vec<_> = CASSINI_NORMAL_POINTS.iter().filter(|p| p.group == group).collect();
            json!({"group": format!("{group:?}"), "year": rows.iter().map(|p|p.decimal_year_utc).collect::<Vec<_>>(),
                "residual_two_way_m": rows.iter().map(|p|p.residual_two_way_m).collect::<Vec<_>>()})
        }).collect();
    json!({
        "favored_deg": standard.best_nu_deg,
        "legacy_favored_deg": favored_true_anomaly(&brown_batygin_orbit(), 1440).to_degrees(),
        "n": standard.n,
        "display_window_deg": [80.0, 150.0],
        "observations": observed,
        "equal_points": standard,
        "equal_groups": balanced,
        "earlier": earlier,
        "published": {"favored_deg": PREFERRED_TRUE_ANOMALY_DEG},
        "comparison": Comparison::ContextOnly.evaluate(standard.best_nu_deg,
            "later residuals and a partial orbit fit"),
    })
}
