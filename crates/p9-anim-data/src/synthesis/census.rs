use p9_core::analysis::circular::{mean_resultant_length, rayleigh_p_value};
use p9_core::data::etno::BROWN_2017_SAMPLE;
use p9_rubin_watch::battery::{ClusterStats, run};
use p9_rubin_watch::ledger::{Ledger, Tier};
use serde_json::{Value, json};
use std::path::Path;

/// Invert the canonical finite-n test, using symmetric directions with exactly
/// the requested mean resultant length. The trial sample is only a numerical
/// device for finding the threshold; it is never drawn as observational data.
fn threshold(n: usize, alpha: f64) -> f64 {
    let (mut low, mut high) = (0.0, 1.0);
    for _ in 0..60 {
        let r = (low + high) / 2.0;
        let odd = n % 2;
        let cosine = (n as f64 * r - odd as f64) / (n - odd) as f64;
        let angle = cosine.clamp(-1.0, 1.0).acos();
        let mut angles = vec![0.0; odd];
        for _ in 0..n / 2 {
            angles.extend([angle, -angle]);
        }
        if rayleigh_p_value(&angles) > alpha {
            low = r;
        } else {
            high = r;
        }
    }
    (low + high) / 2.0
}

fn sample(name: &str, angles: &[f64], stats: &ClusterStats) -> Value {
    let directions: Vec<[f64; 2]> = angles.iter().map(|v| [v.cos(), v.sin()]).collect();
    let n = angles.len() as f64;
    let mean = [
        angles.iter().map(|a| a.cos()).sum::<f64>() / n,
        angles.iter().map(|a| a.sin()).sum::<f64>() / n,
    ];
    let prefix_stats: Vec<Value> = (0..=angles.len()).map(|n| {
        let prefix = &angles[..n];
        let denom = n.max(1) as f64;
        json!({"n":n,"r_bar":mean_resultant_length(prefix),"rayleigh_p":rayleigh_p_value(prefix),
            "mean_vector":[prefix.iter().map(|a|a.cos()).sum::<f64>()/denom,
                prefix.iter().map(|a|a.sin()).sum::<f64>()/denom]})
    }).collect();
    json!({"name":name,"directions":directions,"mean_vector":mean,"stats":stats,
        "prefix_stats":prefix_stats})
}

pub fn export() -> Value {
    let ledger = Ledger::load(Path::new("rubin_watch/etno_ledger.json")).expect("ETNO ledger");
    let battery = run(&ledger, &[]);
    let frozen: Vec<f64> = BROWN_2017_SAMPLE
        .iter()
        .map(|o| o.longitude_of_perihelion())
        .collect();
    let selected = |tier| {
        ledger
            .objects
            .iter()
            .filter(move |o| {
                o.tier == tier
                    && o.class_tags.iter().any(|t| t == "etno_vetted_class")
                    && o.elements.e < 1.0
            })
            .map(|o| o.elements.varpi_deg.to_radians())
            .collect::<Vec<_>>()
    };
    let vetted = selected(Tier::Vetted);
    let mut both = vetted.clone();
    both.extend(selected(Tier::Provisional));
    let samples = vec![
        sample("Frozen paper sample", &frozen, &battery.baseline_frozen),
        sample("Vetted census", &vetted, battery.vetted.as_ref().unwrap()),
        sample(
            "With provisional orbits",
            &both,
            battery.with_provisional.as_ref().unwrap(),
        ),
    ];
    let alpha = 0.05;
    let n_max = both.len().max(frozen.len()) + 3;
    let thresholds: Vec<Value> = (3..=n_max)
        .map(|n| json!({"n":n,"r":threshold(n, alpha)}))
        .collect();
    json!({"ledger_n":ledger.objects.len(),
        "vetted_n":ledger.objects.iter().filter(|o|o.tier == Tier::Vetted).count(),
        "generated_utc":ledger.generated_utc,"samples":samples,
        "significance_alpha":alpha,"thresholds":thresholds,"plot_n_max":n_max})
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finite_sample_threshold_matches_the_core_test() {
        let alpha = 0.05;
        for n in [6, 10, 20, 50] {
            let critical_r = threshold(n, alpha);
            let angle = critical_r.acos();
            let mut directions = vec![angle; n / 2];
            directions.extend(vec![-angle; n / 2]);
            assert!((rayleigh_p_value(&directions) - alpha).abs() < 1e-10);
            assert!(threshold(n + 1, alpha) < critical_r);
        }
    }
}
