//! Physical-time footprints from the archived, bounded BB21 experiment.
//! The legacy mass-boosted end-state statistic is deliberately not reused.
use p9_2021_oort_cloud::footprints::{
    A_MIN_AU, DirectRun, I_MAX_DEG, PAPER_DURATION_GYR, PAPER_MIN_TIME_GYR, Q_MAX_AU, Q_MIN_AU,
};
use serde_json::{Value, json};

fn summarize(run: &DirectRun) -> Value {
    let n = run.footprint_count();
    let anti: usize = run.particles.iter().map(|p| p.anti_aligned_samples).sum();
    let fractions_without_one: Vec<f64> = run
        .particles
        .iter()
        .filter(|p| p.observable_samples > 0 && n > p.observable_samples)
        .map(|p| (anti - p.anti_aligned_samples) as f64 / (n - p.observable_samples) as f64)
        .collect();
    let leave_one_body_out_range = if fractions_without_one.is_empty() {
        None
    } else {
        Some([
            fractions_without_one
                .iter()
                .copied()
                .fold(f64::INFINITY, f64::min),
            fractions_without_one
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max),
        ])
    };
    let bins = run.varpi_histogram.len();
    json!({
        "n_initial": run.config.n_particles,
        "n_distinct_observable": run.distinct_observable(),
        "n_footprints": n,
        "n_anti_aligned": anti,
        "fraction": run.anti_aligned_fraction(),
        "leave_one_body_out_range": leave_one_body_out_range,
        "sensitivity_note": "leave-one-body-out range, not a confidence interval",
        "max_body_footprint_share": if n == 0 { None } else {
            Some(run.particles.iter().map(|p|p.observable_samples).max().unwrap() as f64 / n as f64)
        },
        "times_gyr": run.times_gyr,
        "n_observable": run.n_observable,
        "histogram": run.varpi_histogram,
        "histogram_centres_deg": (0..bins).map(|i|-180. + (i as f64 + 0.5)*360./bins as f64).collect::<Vec<_>>(),
        "histogram_fraction": run.varpi_histogram.iter().map(|&c|if n==0 {0.} else {c as f64/n as f64}).collect::<Vec<_>>(),
        "n_survivors": run.final_elements.iter().filter(|e|e.is_some()).count(),
        "unresolved": run.unresolved,
        "boundary_removed": run.boundary_removed,
        "duration_gyr": run.integrated_gyr,
        "sample_myr": run.config.sample_myr,
        "elapsed_seconds": run.elapsed_seconds,
        "seed": run.config.seed,
    })
}

pub fn export() -> Value {
    let provenance: Value = serde_json::from_str(include_str!(
        "../../../p9-2021-oort-cloud/data/direct-provenance.json"
    ))
    .expect("archived run provenance");
    let ioc: DirectRun = serde_json::from_str(include_str!(
        "../../../p9-2021-oort-cloud/data/direct-ioc.json"
    ))
    .expect("archived IOC run");
    let disk: DirectRun = serde_json::from_str(include_str!(
        "../../../p9-2021-oort-cloud/data/direct-disk.json"
    ))
    .expect("archived disk run");
    json!({
        "ioc": summarize(&ioc), "disk": summarize(&disk),
        "archived": {"rerun": false, "source_commit": provenance["source_commit"]},
        "f_varpi_ioc": ioc.anti_aligned_fraction(),
        "f_varpi_scattered": disk.anti_aligned_fraction(),
        "paper_duration_gyr": PAPER_DURATION_GYR,
        "cuts": {"time_min_gyr": PAPER_MIN_TIME_GYR, "a_min_au": A_MIN_AU,
                 "q_min_au": Q_MIN_AU, "q_max_au": Q_MAX_AU, "i_max_deg": I_MAX_DEG},
        // BB21 Section IV, combined IOC/control dynamical footprints (not Table 1 bodies).
        "published": {"f_varpi_ioc": 0.67, "f_varpi_scattered": 0.88},
        "scope": "synthetic IOC; reduced population; no field stars; correlated time footprints",
        "comparison": {"kind": "context_only", "within": null,
            "note": "small synthetic cloud; stellar passages omitted"},
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn leave_one_body_out_needs_another_contributing_body() {
        use p9_2021_oort_cloud::footprints::ParticleFootprints;
        let mut run: DirectRun = serde_json::from_str(include_str!(
            "../../../p9-2021-oort-cloud/data/direct-ioc.json"
        ))
        .unwrap();
        run.particles = vec![
            ParticleFootprints {
                observable_samples: 10,
                anti_aligned_samples: 10,
            },
            ParticleFootprints::default(),
        ];
        assert!(summarize(&run)["leave_one_body_out_range"].is_null());
        run.particles.push(ParticleFootprints {
            observable_samples: 10,
            anti_aligned_samples: 0,
        });
        assert_eq!(summarize(&run)["leave_one_body_out_range"], json!([0., 1.]));
        run.particles = vec![ParticleFootprints::default(); run.config.n_particles];
        run.varpi_histogram.fill(0);
        let empty = summarize(&run);
        assert!(empty["fraction"].is_null());
        assert!(empty["leave_one_body_out_range"].is_null());
        assert!(empty["max_body_footprint_share"].is_null());
    }
    #[test]
    fn archive_counts_are_footprints_not_final_bodies() {
        let d = export();
        assert!(d["comparison"]["within"].is_null());
        for key in ["ioc", "disk"] {
            let c = &d[key];
            let n = c["n_footprints"].as_u64().unwrap();
            let anti = c["n_anti_aligned"].as_u64().unwrap();
            assert!(anti <= n);
            assert_eq!(
                c["n_survivors"].as_u64().unwrap()
                    + c["boundary_removed"].as_u64().unwrap()
                    + c["unresolved"].as_u64().unwrap(),
                c["n_initial"].as_u64().unwrap()
            );
            assert_eq!(
                c["histogram"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|v| v.as_u64().unwrap())
                    .sum::<u64>(),
                n
            );
            assert!(
                c["n_distinct_observable"].as_u64().unwrap() <= c["n_initial"].as_u64().unwrap()
            );
            assert!((c["duration_gyr"].as_f64().unwrap() - PAPER_DURATION_GYR).abs() < 1e-7);
            if n > 0 {
                assert!((c["fraction"].as_f64().unwrap() - anti as f64 / n as f64).abs() < 1e-14);
            } else {
                assert!(c["fraction"].is_null());
            }
        }
    }
}
