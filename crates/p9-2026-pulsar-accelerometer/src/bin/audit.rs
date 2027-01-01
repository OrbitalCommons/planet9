//! Numerical/input-choice diagnostics, without optimizing any choice to a target.
use p9_2026_pulsar_accelerometer::ensemble::{inputs, run_with_inputs};
use serde_json::json;
fn main() {
    rayon::ThreadPoolBuilder::new()
        .num_threads(6)
        .build_global()
        .unwrap();
    let mut results = Vec::new();
    for case in [
        "baseline",
        "sky_2048",
        "sky_8192",
        "seed_20270101",
        "posterior_every_second",
        "grid_4097",
        "J0437_DR3",
        "J0737_2.5PN",
        "MW2014_force_plus_10_percent",
    ] {
        let mut input = inputs();
        let sky = match case {
            "sky_2048" => 2048,
            "sky_8192" => 8192,
            _ => 512,
        };
        let seed = if case == "seed_20270101" {
            20270101
        } else {
            20261231
        };
        match case {
            // Every second draw still spans the whole chain; a truncation
            // would keep only its first half.
            "posterior_every_second" => {
                input.posterior.coefficients = input
                    .posterior
                    .coefficients
                    .into_iter()
                    .step_by(2)
                    .collect();
            }
            "grid_4097" => {
                input.distances_kpc = input.distances_kpc.iter().step_by(2).copied().collect();
                for m in &mut input.models {
                    for grid in &mut m.galactic {
                        *grid = grid.iter().step_by(2).copied().collect();
                    }
                }
                for grid in &mut input.posterior.mean {
                    *grid = grid.iter().step_by(2).copied().collect();
                }
                for basis in &mut input.posterior.basis {
                    for grid in basis {
                        *grid = grid.iter().step_by(2).copied().collect();
                    }
                }
            }
            "J0437_DR3" => {
                // Reardon2024 Table1 alternative final DR3 column, not a fitted choice.
                let s = input
                    .sources
                    .iter_mut()
                    .find(|s| s.name == "J0437-4715")
                    .unwrap();
                s.parallax = [6.43, 0.05];
                s.period = [5.74104635, 0.00000019];
                s.pdot = [3.733e-12, 0.003e-12];
            }
            "J0737_2.5PN" => {
                // Kramer2021 Eq45 vs adopted Eq47 including 3.5PN radiation reaction.
                input
                    .sources
                    .iter_mut()
                    .find(|s| s.name == "J0737-3039A/B")
                    .unwrap()
                    .gr = [-1.247810e-12, 0.0000065e-12];
            }
            "MW2014_force_plus_10_percent" => {
                // Deliberate normalization sensitivity, NOT a proposed paper setting.
                for grid in &mut input.models[0].galactic {
                    for a in grid {
                        *a *= 1.1;
                    }
                }
            }
            _ => {}
        }
        let r = run_with_inputs(&input, 100_000, sky, seed);
        println!("{case}: {:?}", r.conservative_envelope);
        results.push(json!({"case":case,"report":r}));
    }
    let out = std::env::args().nth(1).expect("output JSON path");
    std::fs::write(out, serde_json::to_string_pretty(&results).unwrap() + "\n").unwrap();
}
