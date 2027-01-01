//! Film export for `p9-2016-sheppard-etnos`: the numbers its scene and ledger entry draw.

use crate::comparison::Comparison;
use p9_2016_sheppard_etnos::clustering::{ClusterStats, summarize};
use p9_2016_sheppard_etnos::correlation::{FifteenthObject, OmegaCut, fisher_z_95, varpi_omega_r};
use p9_2016_sheppard_etnos::discoveries::{
    A_THRESHOLD_AU, ANTI_ALIGNED_NAME, OUTER_OORT_NAME, Q_THRESHOLD_AU, SHEPPARD_2016_DISCOVERIES,
    clustering_subset,
};
use p9_core::analysis::circular::wrap_to_pi;
use p9_core::data::stable_kbos::{longitude_of_perihelion, stable_kbos};
use serde_json::{Value, json};

use super::p9_2016_evidence::orbit_json;

fn stats_json(s: &ClusterStats) -> Value {
    json!({
        "n": s.n,
        "mean_deg": s.mean_deg,
        "r_bar": s.r_bar,
        "std_deg": s.std_deg,
        "rayleigh_p": s.rayleigh_p,
    })
}

pub fn export() -> Value {
    let known = stable_kbos();
    let subset = clustering_subset();

    let known_orbits: Vec<Value> = known
        .iter()
        .map(|k| orbit_json(k.name, &k.elements))
        .collect();
    let new_orbits: Vec<Value> = SHEPPARD_2016_DISCOVERIES
        .iter()
        .map(|o| {
            let mut orbit = orbit_json(o.name, &o.elements());
            orbit["in_sample"] = json!(subset.iter().any(|s| s.name == o.name));
            orbit["anti_aligned"] = json!(o.name == ANTI_ALIGNED_NAME);
            orbit["outer_oort"] = json!(o.name == OUTER_OORT_NAME);
            orbit
        })
        .collect();

    // Arguments and longitudes of perihelion: the six objects of Batygin &
    // Brown (2016), then the same six plus the two new sample members.
    let known_omega: Vec<f64> = known.iter().map(|k| k.elements.omega).collect();
    let known_varpi: Vec<f64> = known
        .iter()
        .map(|k| longitude_of_perihelion(&k.elements))
        .collect();
    let mut after_omega = known_omega.clone();
    let mut after_varpi = known_varpi.clone();
    for o in &subset {
        after_omega.push(o.omega_deg.to_radians());
        after_varpi.push(o.longitude_of_perihelion());
    }

    let before_varpi_stats = summarize(&known_varpi);
    let cluster_varpi = before_varpi_stats
        .mean_deg
        .expect("clustered sample has a mean direction")
        .to_radians();
    let offset = |name: &str| -> f64 {
        let o = SHEPPARD_2016_DISCOVERIES
            .iter()
            .find(|o| o.name == name)
            .expect("object is in the discovery table");
        wrap_to_pi(o.longitude_of_perihelion() - cluster_varpi)
            .to_degrees()
            .abs()
    };

    let (shown_r, (lo, hi), readings, lowest, highest) = varpi_omega_readings();

    json!({
        "known": known_orbits,
        "new": new_orbits,
        "a_threshold": A_THRESHOLD_AU,
        "q_threshold": Q_THRESHOLD_AU,
        "n_before": known.len(),
        "n_after": known.len() + subset.len(),
        "omega_before": stats_json(&summarize(&known_omega)),
        "omega_after": stats_json(&summarize(&after_omega)),
        "varpi_before": stats_json(&before_varpi_stats),
        "varpi_after": stats_json(&summarize(&after_varpi)),
        "sr349_offset_deg": offset("2014 SR349"),
        "ft28_offset_deg": offset(ANTI_ALIGNED_NAME),
        "varpi_omega_abs_r": shown_r.abs(),
        "varpi_omega_abs_r_ci95": [lo.abs().min(hi.abs()), lo.abs().max(hi.abs())],
        "varpi_omega_readings": readings,
        "comparison": Comparison::ContextOnly.evaluate(shown_r.abs(), &format!(
            "15th object and angle cut unstated; |r| {:.2} to {:.2}",
            lowest, highest)),
    })
}

/// Pearson r of ϖ against ω on every reading of the paper's 15-object
/// sample. The shown reading is Table 3's 14 plus 2014 FE72 (the literal
/// a > 150 AU, q > 35 AU cut over the paper's two tables), angles as printed.
fn varpi_omega_readings() -> (f64, (f64, f64), Vec<Value>, f64, f64) {
    use FifteenthObject::{Fe72, None, Uh15};
    let mut readings = Vec::new();
    let (mut lowest, mut highest) = (f64::INFINITY, 0.0_f64);
    for (extra, label) in [
        (None, "Table 3 only (14)"),
        (Fe72, "Table 3 + 2014 FE72"),
        (Uh15, "Table 3 + 2013 UH15"),
    ] {
        for (cut, cut_label) in [
            (OmegaCut::Printed, "ω on 0-360°"),
            (OmegaCut::Centred, "ω on ±180°"),
        ] {
            let (r, n) = varpi_omega_r(extra, cut);
            let (lo, hi) = fisher_z_95(r, n);
            if n == 15 {
                lowest = lowest.min(r.abs());
                highest = highest.max(r.abs());
            }
            readings.push(
                json!({"sample": label, "omega_cut": cut_label, "n": n, "r": r,
                "ci95": [lo, hi]}),
            );
        }
    }
    let (shown, n) = varpi_omega_r(Fe72, OmegaCut::Printed);
    (shown, fisher_z_95(shown, n), readings, lowest, highest)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn correlation_stays_context_only_with_every_reading() {
        let d = export();
        assert_eq!(d["comparison"]["kind"], "context_only");
        assert!(d["comparison"]["within"].is_null());
        assert_eq!(d["varpi_omega_readings"].as_array().unwrap().len(), 6);
        let r = d["varpi_omega_abs_r"].as_f64().unwrap();
        let ci = d["varpi_omega_abs_r_ci95"].as_array().unwrap();
        assert!(ci[0].as_f64().unwrap() < r && r < ci[1].as_f64().unwrap());
    }
}
