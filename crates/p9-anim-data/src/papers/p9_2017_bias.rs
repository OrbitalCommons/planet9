//! Film export for `p9-2017-bias`: the numbers its scene and ledger entry draw.

use p9_2017_bias::bias_function::{BiasParams, angular_bias};
use p9_2017_bias::kbo_sample::{SAMPLE_A_MIN_AU, longitudes_of_perihelion, paper_sample_a230};
use p9_2017_bias::paper_statistic::{
    PUBLISHED_P_COMBINED, PUBLISHED_P_GAP, PUBLISHED_P_RAYLEIGH, draw_conditioned_varpi,
    paper_gap_test, two_group_gap,
};
use p9_core::analysis::circular::{circular_mean, mean_resultant_length};
use p9_core::analysis::stats::p_value_to_sigma;
use p9_core::constants::TWO_PI;
use rand::{Rng, SeedableRng};
use serde_json::{Value, json};

use super::p9_2016_evidence::orbit_json;

/// Monte Carlo iterations for the significance test.
const N_TEST: usize = 1_000_000;
/// Synthetic samples drawn for the histogram of chance alignments.
const N_HIST: usize = 40_000;
/// Histogram bins in the two-group gap statistic.
const N_BINS: usize = 40;
/// Longitude steps of the exported bias curve.
const N_LON: usize = 72;

fn histogram(values: &[f64]) -> Vec<f64> {
    let mut counts = vec![0.0; N_BINS];
    for &v in values {
        let k = ((v * N_BINS as f64) as usize).min(N_BINS - 1);
        counts[k] += 1.0 / values.len() as f64;
    }
    counts
}

pub fn export() -> Value {
    let kbos = paper_sample_a230();
    let params = BiasParams::default();
    let test = paper_gap_test(&kbos, N_TEST, 42, &params);

    let varpis = longitudes_of_perihelion(&kbos);
    let r_bar = mean_resultant_length(&varpis);
    let mean_varpi = circular_mean(&varpis).expect("clustered sample has a mean direction");

    // Each parent's PDF holds omega fixed up to its sign mirror (Sec III).
    // Normalize each parent before averaging: objects contribute equally,
    // rather than brighter/easier parents dominating the displayed density.
    let lon_deg: Vec<f64> = (0..=N_LON)
        .map(|k| 360.0 * k as f64 / N_LON as f64)
        .collect();
    let mut bias = vec![0.; N_LON + 1];
    for k in &kbos {
        let weights: Vec<f64> = lon_deg
            .iter()
            .map(|lon| {
                [-1., 1.]
                    .iter()
                    .map(|sign| {
                        angular_bias(
                            lon.to_radians(),
                            sign * k.omega_deg.to_radians(),
                            k.i_deg.to_radians(),
                            &params,
                        )
                    })
                    .sum::<f64>()
                    / 2.
            })
            .collect();
        let norm = weights[..N_LON].iter().sum::<f64>();
        assert!(norm > 0.);
        for (mean, w) in bias.iter_mut().zip(weights) {
            *mean += w / norm / kbos.len() as f64;
        }
    }
    let bias_peak = bias.iter().cloned().fold(0.0, f64::max);

    // Chance alignments of ten objects: drawn uniformly, and drawn from the
    // bias (rejection sampling against the crate's angular bias, as its own
    // Monte Carlo does).
    let mut rng = rand::rngs::StdRng::seed_from_u64(2017);
    let mut uniform = Vec::with_capacity(N_HIST);
    let mut biased = Vec::with_capacity(N_HIST);
    for _ in 0..N_HIST {
        let flat: Vec<f64> = kbos.iter().map(|_| rng.gen_range(0.0..TWO_PI)).collect();
        uniform.push(two_group_gap(&flat).unwrap().to_degrees() / 180.);
        let drawn: Vec<f64> = kbos
            .iter()
            .map(|kbo| {
                draw_conditioned_varpi(kbo, &params, &mut rng).expect("nonzero selection support")
            })
            .collect();
        biased.push(two_group_gap(&drawn).unwrap().to_degrees() / 180.);
    }
    let exceed = |set: &[f64]| {
        set.iter()
            .filter(|&&r| r >= test.observed_gap_deg / 180.)
            .count() as f64
            / N_HIST as f64
    };

    let objects: Vec<Value> = kbos
        .iter()
        .map(|k| orbit_json(k.name, &k.elements()))
        .collect();
    let edges: Vec<f64> = (0..=N_BINS)
        .map(|k| 180. * k as f64 / N_BINS as f64)
        .collect();

    json!({
        "objects": objects,
        "n_sample": kbos.len(),
        "a_min_au": SAMPLE_A_MIN_AU,
        // Brown Sec V combines the gap and omega sign tests under independence.
        "published_p_combined": PUBLISHED_P_COMBINED,
        "published_p_gap": PUBLISHED_P_GAP,
        "published_p_rayleigh": PUBLISHED_P_RAYLEIGH,
        "r_bar": r_bar,
        "mean_varpi_deg": mean_varpi.to_degrees().rem_euclid(360.0),
        "p_gap": test.p_gap,
        "gap_mc_se": test.gap_mc_se,
        "observed_gap_deg": test.observed_gap_deg,
        "p_rayleigh": test.p_rayleigh,
        "p_omega_sign": test.p_omega_sign,
        "p_combined": test.p_product,
        "gap_exceedances": test.gap_exceedances,
        "rayleigh_exceedances": test.rayleigh_exceedances,
        "n_within_mean_hemisphere": varpis.iter().filter(|&&v|(v-mean_varpi).cos()>0.).count(),
        "hemisphere_half_width_deg": 90.0,
        "n_iterations": test.n_iterations,
        "sigma_gap": p_value_to_sigma(test.p_gap),
        "sigma": p_value_to_sigma(test.p_product),
        "bias": {
            "lon_deg": lon_deg,
            "weight": bias.iter().map(|b| b / bias_peak).collect::<Vec<_>>(),
        },
        "chance": {
            "edges": edges,
            "uniform": histogram(&uniform),
            "biased": histogram(&biased),
            "p_uniform": exceed(&uniform),
            "p_biased": exceed(&biased),
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn headline_and_histogram_use_gap_not_rayleigh() {
        let d = export();
        assert!(d.get("p_varpi").is_none());
        assert_eq!(d["gap_exceedances"], 13248);
        assert_eq!(d["chance"]["edges"][N_BINS], 180.0);
        assert!((d["observed_gap_deg"].as_f64().unwrap() - 118.2).abs() < 1e-10);
        for kind in ["uniform", "biased"] {
            let sum: f64 = d["chance"][kind]
                .as_array()
                .unwrap()
                .iter()
                .map(|n| n.as_f64().unwrap())
                .sum();
            assert!((sum - 1.).abs() < 1e-10);
        }
        let p = d["chance"]["p_biased"].as_f64().unwrap();
        let se = (0.013248_f64 * (1. - 0.013248) / N_HIST as f64).sqrt();
        assert!(
            (p - 0.013248).abs() < 5. * se,
            "histogram and headline sample the same null"
        );
    }
}
